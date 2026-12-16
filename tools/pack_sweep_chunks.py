"""Pack immutable DynSysLab sweep chunks into an appendable SQLite archive."""

import argparse
import ast
from contextlib import ExitStack, closing
import hashlib
import io
import json
import os
from pathlib import Path
import re
import sqlite3
import struct
import subprocess
import time
import zipfile

from sweep_archive_overviews import publish_overviews


ARCHIVE_DIRECTORY = "bifurcations"
CATALOG = "catalog.sqlite"
STAGING = "sweep-chunks.sqlite"
CATALOG_SCHEMA = """
CREATE TABLE IF NOT EXISTS chunk_locations(path TEXT PRIMARY KEY, file TEXT NOT NULL);
CREATE TABLE IF NOT EXISTS systems(system TEXT PRIMARY KEY, file TEXT NOT NULL UNIQUE);
PRAGMA user_version = 1;
"""
SCHEMA = """
CREATE TABLE IF NOT EXISTS chunks(
    path TEXT PRIMARY KEY,
    byte_count INTEGER NOT NULL,
    mtime_ns INTEGER NOT NULL,
    sha256 BLOB NOT NULL CHECK(length(sha256) = 32),
    npz BLOB NOT NULL CHECK(length(npz) = byte_count)
);
CREATE TABLE IF NOT EXISTS members(
    path TEXT NOT NULL REFERENCES chunks(path),
    name TEXT NOT NULL,
    npy BLOB NOT NULL,
    PRIMARY KEY(path, name)
) WITHOUT ROWID;
CREATE TABLE IF NOT EXISTS chunk_headers(
    path TEXT PRIMARY KEY REFERENCES chunks(path),
    sweep_id TEXT NOT NULL,
    points INTEGER NOT NULL,
    axes INTEGER NOT NULL,
    dimension INTEGER NOT NULL,
    component REAL,
    wrap REAL,
    orbits INTEGER NOT NULL,
    rows BLOB NOT NULL
);
CREATE TABLE IF NOT EXISTS diagrams(
    id TEXT PRIMARY KEY,
    definition_json TEXT NOT NULL
);
CREATE TABLE IF NOT EXISTS diagram_chunks(
    diagram_id TEXT NOT NULL REFERENCES diagrams(id),
    path TEXT NOT NULL REFERENCES chunks(path),
    PRIMARY KEY(diagram_id, path)
) WITHOUT ROWID;
PRAGMA user_version = 1;
"""
HOT_MEMBERS = {
    "metadata_json.npy", "value.npy", "orbit_coordinates.npy", "point_coordinates.npy",
    "orbit_point.npy", "orbit_start.npy", "point_index.npy", "sample_count.npy",
    "final_state.npy",
}


def sources(root):
    """Return the published sweep chunk files under root, sorted by path."""
    return sorted((root / "sweeps").glob("*/chunks/points-*.npz"))


def append_chunks(connection, root, paths):
    """Append chunks not yet in the archive and return how many were added; refuse changed or conflicting chunks."""
    known = {
        row[0]: row[1:] for row in connection.execute("SELECT path,byte_count,mtime_ns,sha256 FROM chunks")
    }
    added = 0
    for source in paths:
        key = source.relative_to(root).as_posix()
        before = source.stat()
        existing = known.get(key)
        if existing and existing[:2] == (before.st_size, before.st_mtime_ns):
            continue
        payload = source.read_bytes()
        after = source.stat()
        if (before.st_size, before.st_mtime_ns) != (after.st_size, after.st_mtime_ns):
            raise RuntimeError(f"Chunk changed while packing: {key}")
        digest = hashlib.sha256(payload).digest()
        if existing:
            if existing[2] != digest:
                raise RuntimeError(f"Published chunk path contains different data: {key}")
            continue
        with zipfile.ZipFile(io.BytesIO(payload)) as archive:
            members = [(key, name.removesuffix(".npy"), archive.read(name))
                       for name in archive.namelist() if name in HOT_MEMBERS]
            if not any(name == "metadata_json" for _, name, _ in members):
                raise RuntimeError(f"No chunk metadata: {key}")
        connection.execute("INSERT INTO chunks VALUES (?,?,?,?,?)",
                           (key, len(payload), after.st_mtime_ns, digest, payload))
        connection.executemany("INSERT INTO members VALUES (?,?,?)", members)
        added += 1
        if added % 24 == 0:
            connection.commit()
        if added % 100 == 0:
            print(f"Packed {added:,} newly published chunks", flush=True)
    connection.commit()
    return added


def npy_metadata(data):
    """Split an NPY byte string into its parsed header and its raw payload."""
    if data[:6] != bytes((147, 78, 85, 77, 80, 89)):
        raise ValueError("Invalid NPY header")
    offset = 10 if data[6] == 1 else 12
    length = int.from_bytes(data[8:offset], "little")
    return ast.literal_eval(data[offset:offset + length].decode("latin1").strip()), data[offset + length:]


def npy_numbers(data):
    """Decode a numeric NPY byte string into its values."""
    header, raw = npy_metadata(data)
    shape = header["shape"]
    descriptor = header["descr"]
    kind = {"f4": "f", "f8": "d", "i4": "i", "i8": "q", "u4": "I", "u8": "Q"}.get(descriptor[1:])
    if not kind:
        raise ValueError(f"Unsupported numeric NPY dtype: {descriptor}")
    order = ">" if descriptor[0] == ">" else "<"
    values = [number for (number,) in struct.iter_unpack(order + kind, raw)]
    if header["fortran_order"] and len(shape) == 2:
        rows, cols = shape
        values = [values[i + j * rows] for i in range(rows) for j in range(cols)]
    return values


def decode_chunk_metadata(data):
    """Decode the metadata_json member of a chunk into a dictionary."""
    header, payload = npy_metadata(data)
    descriptor = header["descr"]
    codec = "utf-32-be" if descriptor.startswith(">U") else "utf-32-le" if "U" in descriptor else "utf-8"
    return json.loads(payload.decode(codec).rstrip(chr(0)))


def build_chunk_header(path, arrays):
    """Build the indexed header row of one chunk from its hot members."""
    metadata = decode_chunk_metadata(arrays["metadata_json"])
    legacy = metadata["schema"] == "dynsyslab.sweep-chunk/v1"
    coordinate = "point_coordinates" if legacy else "orbit_coordinates"
    coordinates = npy_numbers(arrays[coordinate])
    shape = npy_metadata(arrays[coordinate])[0]["shape"]
    state_shape = npy_metadata(arrays["final_state"])[0]["shape"]
    axes = shape[1] if len(shape) == 2 else 1
    dimension = state_shape[1] if len(state_shape) == 2 else 1
    counts = npy_numbers(arrays["sample_count"])
    points = npy_numbers(arrays["point_index" if legacy else "orbit_point"])
    starts = [0] * len(counts) if legacy else npy_numbers(arrays["orbit_start"])
    if len(coordinates) != axes * len(counts) or len(points) != len(counts) or len(starts) != len(counts):
        raise ValueError("Inconsistent sweep orbit arrays")
    settings = metadata.get("sweep", {}) if not legacy else {}
    values = coordinates + points + starts + counts
    return (path, metadata["sweep_id"], metadata["point_count"], axes, dimension,
            settings.get("value_component"), settings.get("wrap_period"), len(counts),
            struct.pack(f"<{len(values)}d", *values))


def index_chunk_headers(connection):
    """Add header rows for every archived chunk that has none yet."""
    missing = connection.execute(
        "SELECT path FROM chunks WHERE NOT EXISTS (SELECT 1 FROM chunk_headers h WHERE h.path=chunks.path)"
    ).fetchall()
    for (path,) in missing:
        arrays = dict(connection.execute("SELECT name,npy FROM members WHERE path=? AND name<>'value'", (path,)))
        try:
            row = build_chunk_header(path, arrays)
        except (KeyError, ValueError, SyntaxError, struct.error):
            # Older archives can still use the native NPZ reader.
            continue
        connection.execute("INSERT OR IGNORE INTO chunk_headers VALUES (?,?,?,?,?,?,?,?,?)", row)
    connection.commit()


def verified_chunks(connection):
    """Check the archive's integrity and every stored chunk's digest; return the chunk count and byte total."""
    check = connection.execute("PRAGMA quick_check").fetchone()
    if check != ("ok",):
        raise RuntimeError(f"Invalid SQLite archive: {check}")
    count = size = 0
    for key, length, digest, payload in connection.execute(
        "SELECT path,byte_count,sha256,npz FROM chunks ORDER BY path"
    ):
        if len(payload) != length or hashlib.sha256(payload).digest() != digest:
            raise RuntimeError(f"Stored bytes failed verification: {key}")
        count += 1
        size += length
    return count, size


def system_filename(system):
    """Return the archive file name for a system, hashed when the name is not a safe identifier."""
    if re.fullmatch(r"[a-z0-9][a-z0-9_-]*", system) and system != "catalog":
        return f"{system}.sqlite"
    return f"system-{hashlib.sha256(system.encode()).hexdigest()[:20]}.sqlite"


def normalized(value):
    """Return value with nested dictionaries and lists normalized for stable comparison."""
    if isinstance(value, dict):
        return {key: normalized(item) for key, item in value.items()}
    if isinstance(value, list):
        return [normalized(item) for item in value]
    if isinstance(value, (int, float)) and not isinstance(value, bool):
        return float(format(value, ".12g")) or 0.0
    return value


def diagram_definition(description):
    """Return the physics and axes that identify a bifurcation diagram from its job description."""
    definition = json.loads(description)
    physics = {"system": definition["system"]}
    axes = definition["axes"]
    for path, *_ in axes:
        keys = path.split(".")
        parent = physics
        for key in keys[:-1]:
            if not isinstance(parent, dict) or key not in parent:
                parent = None
                break
            parent = parent[key]
        if isinstance(parent, dict):
            parent[keys[-1]] = None
    physics["axes"] = axes
    physics["section"] = {key: value for key, value in definition["section"].items() if key not in {"cycles_per_block", "transient", "segments"}}
    return json.dumps(normalized(physics), sort_keys=True, separators=(",", ":"))


def known_diagrams(root):
    """Read the diagrams known to the job manager and their definitions."""
    index = root / "job_manager" / "state.sqlite"
    if not index.is_file():
        return {}, {}
    with closing(sqlite3.connect(index.as_uri() + "?mode=ro", uri=True, timeout=10)) as connection:
        definitions = {}
        for key, system, description in connection.execute("SELECT settings_key,system,description_json FROM sweep_settings"):
            definition = diagram_definition(description)
            identity = hashlib.sha256(definition.encode()).hexdigest()
            definitions[key] = (system, identity, definition)
        groups = {}
        for path, key in connection.execute(
            "SELECT DISTINCT chunk_path,settings_key FROM sweep_points WHERE chunk_path LIKE 'sweeps/%/chunks/%'"
        ):
            if key in definitions:
                groups.setdefault(path, set()).add(definitions[key])
    return groups, definitions


def route_sources(root):
    """Assign each published chunk to the system archive it belongs to."""
    indexed, definitions = known_diagrams(root)
    status_keys = {}
    systems = {}
    for path in sources(root):
        key = path.relative_to(root).as_posix()
        diagrams = indexed.get(key)
        if not diagrams:
            sweep = path.parent.parent
            if sweep not in status_keys:
                try:
                    status = json.loads((sweep / "status.json").read_text(encoding="utf-8"))
                    status_keys[sweep] = status.get("sweep", {}).get("settings_key")
                except (FileNotFoundError, json.JSONDecodeError):
                    status_keys[sweep] = None
            definition = definitions.get(status_keys[sweep])
            diagrams = {definition} if definition else set()
        owners = {diagram[0] for diagram in diagrams}
        if len(owners) > 1:
            raise RuntimeError(f"Chunk belongs to multiple dynamical systems: {key}")
        system = next(iter(owners), "unclassified")
        systems.setdefault(system, []).append((path, key, diagrams))
    return systems


def setup(connection, database, schema):
    """Configure a new or existing archive database and create its schema."""
    if database.stat().st_size == 0:
        connection.execute("PRAGMA page_size = 16384")
    connection.execute("PRAGMA journal_mode = WAL")
    connection.execute("PRAGMA synchronous = NORMAL")
    connection.execute("PRAGMA foreign_keys = ON")
    connection.executescript(schema)


def adopt_staging(root, target, systems):
    legacy = root / STAGING
    if not legacy.is_file() or len(systems) != 1:
        raise RuntimeError("Adoption needs a verified staging archive and exactly one system")
    with closing(sqlite3.connect(legacy, timeout=30)) as db:
        count, size = verified_chunks(db)
        if db.execute("PRAGMA wal_checkpoint(TRUNCATE)").fetchone()[0] != 0:
            raise RuntimeError("The staging archive is in use")
    if target.exists():
        raise RuntimeError(f"System archive already exists: {target}")
    legacy.rename(target)
    print(f"Adopted {count:,} verified chunks ({size:,} original bytes)", flush=True)


def pack(root, verify_only, adopt, verify):
    """Pack newly published chunks into the central archive, or only verify it."""
    directory = root / ARCHIVE_DIRECTORY
    if verify_only and not (directory / CATALOG).is_file():
        raise RuntimeError("The central archive catalog does not exist")
    directory.mkdir(exist_ok=True)
    systems = {} if verify_only else route_sources(root)
    if adopt:
        if len(systems) != 1:
            raise RuntimeError("Staging adoption requires exactly one dynamical system")
        adopt_staging(root, directory / system_filename(next(iter(systems))), systems)
    with ExitStack() as stack:
        db = directory / CATALOG
        catalog = stack.enter_context(closing(sqlite3.connect(db, timeout=30)))
        if not verify_only:
            setup(catalog, db, CATALOG_SCHEMA)
            for system, entries in systems.items():
                name = system_filename(system)
                target = directory / name
                with closing(sqlite3.connect(target, timeout=30)) as archive:
                    setup(archive, target, SCHEMA)
                    new = append_chunks(archive, root, (source for source, _, _ in entries))
                    index_chunk_headers(archive)
                    for _, key, diagrams in entries:
                        for _, identity, definition in diagrams:
                            archive.execute("INSERT OR IGNORE INTO diagrams VALUES (?,?)", (identity, definition))
                            archive.execute("INSERT OR IGNORE INTO diagram_chunks VALUES (?,?)", (identity, key))
                    archive.commit()
                    if new or verify:
                        print(f"{system}. Added {new:,} chunks", flush=True)
                # A catalog lookup becomes visible only after the system database commits.
                catalog.execute("INSERT OR IGNORE INTO systems VALUES (?,?)", (system, name))
                catalog.executemany("INSERT OR IGNORE INTO chunk_locations VALUES (?,?)",
                                    ((key, name) for _, key, _ in entries))
                catalog.commit()
            publish_overviews(root, directory, catalog)
        if verify:
            systems = catalog.execute("SELECT system,file FROM systems ORDER BY system").fetchall()
            for system, name in systems:
                path = directory / name
                expected = {row[0] for row in catalog.execute("SELECT path FROM chunk_locations WHERE file=?", (name,))}
                with closing(sqlite3.connect(path.as_uri() + "?mode=ro", uri=True, timeout=30)) as archive:
                    # Publishers commit the system file before making a catalog entry
                    # visible. Entries already observed in the catalog must all exist.
                    archived = {row[0] for row in archive.execute("SELECT path FROM chunks")}
                    if expected - archived:
                        raise RuntimeError(f"The catalog names missing chunks in {path}")
                    count, size = verified_chunks(archive)
                    diagrams = archive.execute("SELECT count(*) FROM diagrams").fetchone()[0]
                print(f"{system}. Verified {diagrams:,} diagrams, {count:,} chunks, {size:,} original bytes in {path}",
                      flush=True)


def statuses(root):
    """Read the status.json of every sweep under root."""
    result = {}
    for path in (root / "sweeps").glob("*/status.json"):
        try:
            result[path.parent.name] = json.loads(path.read_text(encoding="utf-8"))
        except (FileNotFoundError, json.JSONDecodeError):
            continue
    return result


def protected_chunks(root, status):
    index = root / "job_manager" / "state.sqlite"
    if not index.is_file():
        return {key for key, value in status.items() if value.get("state") != "completed"}, set()
    with closing(sqlite3.connect(index.as_uri() + "?mode=ro", uri=True, timeout=10)) as db:
        active = {array[6:] for (array,) in db.execute("""
            SELECT DISTINCT array_id FROM jobs
            WHERE array_id LIKE 'array-%' AND status NOT IN ('completed','failed','cancelled','quarantined')
        """) if array[6:] in status}
        active |= {key for key, value in status.items() if value.get("state") in ("running", "queued", "stalled", "incomplete")}
        keys = {status[key].get("sweep", {}).get("settings_key") for key in active}
        if None in keys or "" in keys:
            raise RuntimeError("An active sweep has no settings key. Keep its compatible loose files until it is identified.")
        referenced = set()
        for sweep in active:
            referenced.update(row[0] for row in db.execute("""
                SELECT DISTINCT p.chunk_path FROM sweep_members m
                JOIN sweep_points p USING (orbit_key) WHERE m.sweep_id=?
            """, (sweep,)))
        for key in keys:
            referenced.update(row[0] for row in db.execute(
                "SELECT DISTINCT chunk_path FROM sweep_points WHERE settings_key=?", (key,)
            ))
    return active, referenced


def open_catalog(root):
    catalog = root / ARCHIVE_DIRECTORY / CATALOG
    return closing(sqlite3.connect(catalog.as_uri() + "?mode=ro", uri=True, timeout=30))


def open_system(root, file):
    if Path(file).name != file or Path(file).suffix != ".sqlite":
        raise RuntimeError(f"Invalid archive catalog filename: {file}")
    path = root / ARCHIVE_DIRECTORY / file
    return closing(sqlite3.connect(path.as_uri() + "?mode=ro", uri=True, timeout=30))


def retire_loose(root, dry_run):
    """Delete loose chunk files of completed sweeps that match their verified archive copy (dry_run only counts them)."""
    status = statuses(root)
    active, referenced = protected_chunks(root, status)
    candidates = []
    kept = 0
    with ExitStack() as stack:
        catalog = stack.enter_context(open_catalog(root))
        archives = {}
        for source in sources(root):
            key = source.relative_to(root).as_posix()
            sweep = source.parent.parent.name
            if sweep in active or key in referenced or status.get(sweep, {}).get("state") != "completed":
                kept += 1
                continue
            location = catalog.execute("SELECT file FROM chunk_locations WHERE path=?", (key,)).fetchone()
            if not location:
                kept += 1
                continue
            file = location[0]
            if file not in archives:
                archives[file] = stack.enter_context(open_system(root, file))
            row = archives[file].execute("SELECT sha256,byte_count,npz FROM chunks WHERE path=?", (key,)).fetchone()
            if not row:
                raise RuntimeError(f"Missing catalog entry in system archive: {key}")
            digest, length, stored = row
            if not source.resolve(strict=True).is_relative_to(root / "sweeps"):
                raise RuntimeError(f"Loose chunk resolves outside the sweep archive: {key}")
            before = source.stat()
            if hashlib.sha256(stored).digest() != digest or hashlib.sha256(source.read_bytes()).digest() != digest:
                raise RuntimeError(f"Loose chunk differs from the verified central copy: {key}")
            if chunk_identity(source.stat()) != chunk_identity(before):
                raise RuntimeError(f"Loose chunk changed while verifying: {key}")
            candidates.append((source, key, before, length))

    if not dry_run and candidates:
        # Finish verification before changing anything. A publisher may have issued
        # a new sweep or a retry during the checksum pass, so check dependencies again.
        status = statuses(root)
        active, referenced = protected_chunks(root, status)
    count = size = 0
    for source, key, before, length in candidates:
        if not dry_run:
            sweep = source.parent.parent.name
            if sweep in active or key in referenced or status.get(sweep, {}).get("state") != "completed":
                kept += 1
                continue
            try:
                if chunk_identity(source.stat()) != chunk_identity(before):
                    kept += 1
                    continue
                if not source.resolve(strict=True).is_relative_to(root / "sweeps"):
                    raise RuntimeError(f"Loose chunk resolves outside the sweep archive: {key}")
                source.unlink()
            except (FileNotFoundError, PermissionError):
                kept += 1
                continue
        count += 1
        size += length
    action = "Eligible to retire" if dry_run else "Retired"
    print(f"{action}: {count:,} loose chunks ({size:,} bytes). Kept {kept:,}.", flush=True)


def chunk_identity(stat):
    return stat.st_dev, stat.st_ino, stat.st_size, stat.st_mtime_ns, stat.st_ctime_ns


def restore_chunk(root, key):
    path = Path(key)
    if path.is_absolute() or len(path.parts) != 4 or path.parts[0] != "sweeps" or path.parts[2] != "chunks":
        raise RuntimeError("Use a relative sweeps/<sweep>/chunks/<chunk>.npz key")
    destination = root / path
    if not destination.resolve().is_relative_to(root / "sweeps"):
        raise RuntimeError("The chunk path must stay within the sweep archive")
    with open_catalog(root) as catalog:
        location = catalog.execute("SELECT file FROM chunk_locations WHERE path=?", (path.as_posix(),)).fetchone()
    if not location:
        raise RuntimeError(f"Chunk is not in the central archive: {key}")
    with open_system(root, location[0]) as archive:
        digest, data = archive.execute("SELECT sha256,npz FROM chunks WHERE path=?", (path.as_posix(),)).fetchone()
    if hashlib.sha256(data).digest() != digest:
        raise RuntimeError(f"Stored bytes failed verification: {key}")
    destination.parent.mkdir(parents=True, exist_ok=True)
    if destination.exists():
        if hashlib.sha256(destination.read_bytes()).digest() != digest:
            raise RuntimeError(f"Refusing to overwrite different data: {key}")
        return
    temporary = destination.with_suffix(f".restore-{os.getpid()}.tmp")
    try:
        with temporary.open("xb") as stream:
            stream.write(data)
        os.link(temporary, destination)
    finally:
        temporary.unlink(missing_ok=True)


def follow_archive(root, label_cli=None):
    """Keep packing new chunks every 15 s, and start sweep labelling for chunks without labels."""
    label_job = None
    try:
        while True:
            pack(root, False, False, False)
            if label_cli and label_job and label_job.poll() is not None:
                if label_job.returncode:
                    print(f"Sweep labelling exited with status {label_job.returncode}", flush=True)
                label_job = None
            if label_cli and label_job is None:
                labels = root / "sweep_labels"
                existing = {path.name for path in labels.glob("*.json")}
                missing = set()
                for chunk in sources(root):
                    key = chunk.relative_to(root).as_posix()
                    sidecar = hashlib.sha256(key.encode("utf-8")).hexdigest()[:24] + ".json"
                    sweep = chunk.parent.parent
                    if sidecar not in existing and (sweep / "status.json").is_file():
                        missing.add(sweep.name)
                if missing:
                    flags = subprocess.BELOW_NORMAL_PRIORITY_CLASS | subprocess.CREATE_NO_WINDOW if os.name == "nt" else 0
                    label_job = subprocess.Popen([str(label_cli), "sweep", "labels", *sorted(missing),
                                                  "--archive-root", str(root)], creationflags=flags)
            time.sleep(15)
    except KeyboardInterrupt:
        pass
    finally:
        if label_job and label_job.poll() is None:
            label_job.terminate()
            label_job.wait()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive_root", type=Path)
    parser.add_argument("--verify-only", action="store_true", help="Verify the central archive without appending")
    parser.add_argument("--adopt-staging", action="store_true", help="Adopt a verified single-system staging file")
    parser.add_argument("--append-only", action="store_true", help="Append without rechecking all archived checksums")
    parser.add_argument("--follow", action="store_true", help="Append newly published chunks until stopped")
    parser.add_argument("--label-cli", type=Path,
                        help="Native CLI that labels newly published chunks while following the archive")
    parser.add_argument("--retire-loose", action="store_true",
                        help="Remove byte-verified loose chunks of completed sweeps beyond active dependencies")
    parser.add_argument("--dry-run", action="store_true", help="List the retirement counts without removing files")
    parser.add_argument("--restore-chunk", metavar="PATH", help="Restore one archived NPZ for a legacy reader")
    args = parser.parse_args()
    root = args.archive_root.resolve(strict=True)
    if not (root / "sweeps").is_dir():
        parser.error("archive_root has no sweeps directory")
    if args.verify_only and (args.adopt_staging or args.append_only or args.follow):
        parser.error("--verify-only cannot be combined with an append option")
    if args.dry_run and not args.retire_loose:
        parser.error("--dry-run requires --retire-loose")
    if args.label_cli and (not args.follow or not args.label_cli.is_file()):
        parser.error("--label-cli needs --follow and a native CLI executable")
    if args.restore_chunk:
        restore_chunk(root, args.restore_chunk)
    elif args.retire_loose:
        retire_loose(root, args.dry_run)
    elif args.follow:
        follow_archive(root, args.label_cli.resolve() if args.label_cli else None)
    else:
        pack(root, args.verify_only, args.adopt_staging, not args.append_only)


if __name__ == "__main__":
    main()
