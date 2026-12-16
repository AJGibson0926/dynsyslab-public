"""Audit sweep reuse in the scheduler and duplicate orbit identities in published chunks."""

import argparse
from collections import Counter
from contextlib import closing
import io
import json
from pathlib import Path
import posixpath
import sqlite3
from zipfile import BadZipFile, ZipFile

from pack_sweep_chunks import (
    ARCHIVE_DIRECTORY,
    CATALOG,
    STAGING,
    decode_chunk_metadata,
    open_catalog,
    open_system,
    sources,
    statuses,
)


def tables(db):
    return {row[0] for row in db.execute("SELECT name FROM sqlite_master WHERE type='table'")}


def running_overlap(db):
    running = {row[0] for row in db.execute("SELECT id FROM jobs WHERE status='running'")}
    if not running:
        return 0
    by_job = {}
    for sweep, first, count, job in db.execute(
        "SELECT campaign_id,first_point,point_count,job_id FROM campaign_chunks"
    ):
        if job not in running:
            continue
        by_job.setdefault(job, set()).update(row[0] for row in db.execute("""
            SELECT m.orbit_key FROM sweep_members m
            LEFT JOIN sweep_points p ON p.orbit_key=m.orbit_key
            WHERE m.sweep_id=? AND m.point>=? AND m.point<? AND p.orbit_key IS NULL
        """, (sweep, first, first + count)))
    counts = Counter(key for keys in by_job.values() for key in keys)
    return sum(count > 1 for count in counts.values())


def scheduler_audit(root):
    index = root / "job_manager" / "state.sqlite"
    if not index.is_file():
        return None, None
    with closing(sqlite3.connect(index.as_uri() + "?mode=ro", uri=True, timeout=30)) as db:
        db.execute("BEGIN")
        schema = tables(db)
        if not {"sweep_points", "sweep_members"} <= schema:
            return None, None
        first_sweep = {}
        additional_sweeps = {}
        # One table scan avoids an orbit-ordered scan through the secondary index
        # and a random table lookup for every membership on large archives.
        for key, sweep in db.execute("SELECT orbit_key,sweep_id FROM sweep_members NOT INDEXED"):
            if first_sweep.setdefault(key, sweep) != sweep:
                additional_sweeps.setdefault(key, set()).add(sweep)
        del first_sweep
        shared = len(additional_sweeps)
        uses = sum(len(members) for members in additional_sweeps.values())
        unpublished = set(additional_sweeps)
        del additional_sweeps

        distinct = samples = 0
        canonical_rows_by_chunk = Counter()
        for key, count, file in db.execute("SELECT orbit_key,sample_count,chunk_path FROM sweep_points NOT INDEXED"):
            distinct += 1
            samples += count
            unpublished.discard(key)
            if file.startswith("sweeps/") and "/chunks/" in file:
                canonical_rows_by_chunk[file] += 1
        concurrent = running_overlap(db) if {"jobs", "campaign_chunks"} <= schema else None
    return {
        "published_orbit_keys": distinct,
        "indexed_samples": samples,
        "orbit_keys_shared_by_sweeps": shared,
        "additional_sweep_memberships": uses,
        "shared_unpublished_orbit_keys": len(unpublished),
        "unpublished_orbits_in_multiple_running_chunks": concurrent,
    }, canonical_rows_by_chunk


class ChunkAudit:
    def __init__(self, limit):
        self.limit = limit
        self.counts = Counter()
        self.first_orbit_location = {}
        self.first_digest_location = {}
        self.repeated_keys = set()
        self.repeated_paths = set()
        self.chunk_footprint = {}
        self.duplicates = []
        self.exact_payload_copies = []
        self.unreadable = []

    def check_chunk(self, path, load_metadata, digest=None, size=0):
        if digest is not None:
            prior = self.first_digest_location.setdefault(digest, path)
            if prior != path:
                self.counts["additional_identical_packed_payloads"] += 1
                self.counts["additional_identical_packed_payload_bytes"] += size
                if len(self.exact_payload_copies) < self.limit:
                    self.exact_payload_copies.append({"path": path, "matches": prior})
        try:
            metadata = decode_chunk_metadata(load_metadata())
            if metadata.get("schema") not in {"dynsyslab.sweep-chunk/v1", "dynsyslab.sweep-chunk/v2"}:
                raise ValueError("unsupported sweep-chunk schema")
            notes = metadata.get("orbits", [])
            declared = int(metadata.get("orbit_count", metadata.get("point_count", len(notes))))
            if declared < 0:
                raise ValueError("negative orbit count")
            self.counts["stored_orbit_rows"] += declared
            self.chunk_footprint[path] = (declared, size)
            identified = 0
            for row, note in enumerate(notes[:declared]):
                key = note.get("orbit_key")
                if not key:
                    continue
                identified += 1
                first = self.first_orbit_location.setdefault(key, (path, row))
                if first == (path, row):
                    continue
                self.repeated_keys.add(key)
                self.repeated_paths.update((first[0], path))
                self.counts["additional_rows_with_repeated_orbit_key"] += 1
                if len(self.duplicates) < self.limit:
                    self.duplicates.append({
                        "orbit_key": key, "path": path, "row": row,
                        "first_path": first[0], "first_row": first[1],
                    })
            self.counts["unidentified_orbit_rows"] += declared - identified
        except (OSError, ValueError, KeyError, SyntaxError, TypeError, AttributeError, BadZipFile) as error:
            self.counts["unreadable_chunks"] += 1
            if len(self.unreadable) < self.limit:
                self.unreadable.append({"path": path, "reason": str(error)})

    def report(self, canonical_rows, status_paths):
        references = None
        if canonical_rows is not None:
            totals = Counter()
            for path in self.repeated_paths:
                declared, size = self.chunk_footprint[path]
                indexed = canonical_rows.get(path, 0)
                if not indexed:
                    group = "no_canonical_rows"
                elif indexed < declared:
                    group = "some_canonical_rows"
                else:
                    group = "all_rows_canonical"
                totals[group] += 1
                totals[group + "_npz_bytes"] += size
                if not indexed and path in status_paths:
                    totals["no_canonical_rows_but_listed_in_status"] += 1
            references = {group: totals[group] for group in (
                "some_canonical_rows", "some_canonical_rows_npz_bytes",
                "all_rows_canonical", "all_rows_canonical_npz_bytes",
                "no_canonical_rows", "no_canonical_rows_npz_bytes",
                "no_canonical_rows_but_listed_in_status",
            )}
        return {
            "stored_orbit_rows": self.counts["stored_orbit_rows"],
            "stored_orbit_keys": len(self.first_orbit_location),
            "unidentified_orbit_rows": self.counts["unidentified_orbit_rows"],
            "repeated_stored_orbit_keys": len(self.repeated_keys),
            "additional_rows_with_repeated_orbit_key": self.counts["additional_rows_with_repeated_orbit_key"],
            "additional_identical_packed_payloads": self.counts["additional_identical_packed_payloads"],
            "additional_identical_packed_payload_bytes": self.counts["additional_identical_packed_payload_bytes"],
            "unreadable_chunks": self.counts["unreadable_chunks"],
            "chunks_with_repeated_keys_by_index_references": references,
            "repeated_orbit_examples": self.duplicates,
            "identical_payload_examples": self.exact_payload_copies,
            "unreadable_examples": self.unreadable,
        }


def packed_chunk_metadata(db, key):
    row = db.execute("SELECT npy FROM members WHERE path=? AND name='metadata_json'", (key,)).fetchone()
    if row:
        return row[0]
    (blob,) = db.execute("SELECT npz FROM chunks WHERE path=?", (key,)).fetchone()
    with ZipFile(io.BytesIO(blob)) as chunk:
        return chunk.read("metadata_json.npy")


def loose_chunk_metadata(path):
    with ZipFile(path) as chunk:
        return chunk.read("metadata_json.npy")


def inspect_archives(root, limit, canonical_rows=None):
    audit = ChunkAudit(limit)
    packed_paths = set()

    def inspect_pack(db):
        db.execute("BEGIN")
        for key, digest, size in db.execute("SELECT path,sha256,byte_count FROM chunks ORDER BY path"):
            # A staged or loose copy of an already cataloged path is the same logical archive.
            if key not in packed_paths:
                audit.check_chunk(key, lambda: packed_chunk_metadata(db, key), digest, size)
                packed_paths.add(key)

    if (root / ARCHIVE_DIRECTORY / CATALOG).is_file():
        with open_catalog(root) as catalog:
            filenames = list(catalog.execute("SELECT DISTINCT file FROM systems ORDER BY file"))
        for (filename,) in filenames:
            with open_system(root, filename) as db:
                inspect_pack(db)

    staging = root / STAGING
    if staging.is_file():
        with closing(sqlite3.connect(staging.as_uri() + "?mode=ro", uri=True, timeout=30)) as db:
            inspect_pack(db)

    loose_only = loose_packed = 0
    for path in sources(root):
        key = path.relative_to(root).as_posix()
        if key in packed_paths:
            loose_packed += 1
            continue
        loose_only += 1
        try:
            size = path.stat().st_size
        except OSError:
            size = 0  # check_chunk reports a file that disappears during a live audit
        audit.check_chunk(key, lambda: loose_chunk_metadata(path), size=size)
    status_paths = {
        posixpath.normpath(posixpath.join("sweeps", sweep, result))
        for sweep, status in statuses(root).items() for result in status.get("results", [])
        if isinstance(result, str)
    }
    return {
        "packed_paths": len(packed_paths),
        "loose_only_paths": loose_only,
        "loose_paths_also_packed": loose_packed,
        **audit.report(canonical_rows, status_paths),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive_root", type=Path)
    parser.add_argument("--examples", type=int, default=10, help="maximum examples of each issue to report")
    args = parser.parse_args()
    root = args.archive_root.resolve(strict=True)
    if not (root / "sweeps").is_dir():
        parser.error("archive_root has no sweeps directory")
    if args.examples < 0:
        parser.error("--examples must be nonnegative")
    scheduler, canonical_rows = scheduler_audit(root)
    report = {
        "schema": "dynsyslab.sweep-overlap-audit/v1",
        "scheduler": scheduler,
        "archive": inspect_archives(root, args.examples, canonical_rows),
    }
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
