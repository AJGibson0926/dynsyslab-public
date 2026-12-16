import hashlib
import io
import json
from pathlib import Path
import sqlite3
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch
from zipfile import ZipFile, ZipInfo

from pack_sweep_chunks import CATALOG_SCHEMA, SCHEMA, restore_chunk, retire_loose
from sweep_overlap_audit import inspect_archives, scheduler_audit


def metadata_npy(notes):
    document = json.dumps({
        "schema": "dynsyslab.sweep-chunk/v2",
        "orbit_count": len(notes),
        "orbits": [{"orbit_key": key, "coordinate": 1.0} for key in notes],
    })
    header = f"{{'descr': '|S{len(document)}', 'fortran_order': False, 'shape': (), }}"
    header = header.encode()
    return b"\x93NUMPY\x01\x00" + len(header).to_bytes(2, "little") + header + document.encode()


class SweepOverlapAuditTest(unittest.TestCase):
    def setUp(self):
        temp = TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name)
        for directory in ("bifurcations", "sweeps", "job_manager"):
            (self.root / directory).mkdir()
        self.catalog = self.connect("bifurcations/catalog.sqlite", CATALOG_SCHEMA)
        self.pack = self.connect("bifurcations/test.sqlite", SCHEMA)
        self.catalog.execute("INSERT INTO systems VALUES ('test','test.sqlite')")
        self.catalog.commit()

    def connect(self, path, schema):
        connection = sqlite3.connect(self.root / path)
        connection.executescript(schema)
        self.addCleanup(connection.close)
        return connection

    def add_chunk(self, sweep, notes, payload_tag="", loose=False):
        key = f"sweeps/{sweep}/chunks/points-000000-000001.npz"
        path = self.root / key
        path.parent.mkdir(parents=True)
        (path.parent.parent / "status.json").write_text(json.dumps({
            "state": "completed", "results": [f"chunks/{path.name}"],
        }))
        metadata = metadata_npy(notes)
        buffer = io.BytesIO()
        with ZipFile(buffer, "w") as archive:
            archive.writestr(ZipInfo("metadata_json.npy"), metadata)
            archive.comment = payload_tag.encode()
        payload = buffer.getvalue()
        digest = hashlib.sha256(payload).digest()
        self.pack.execute("INSERT INTO chunks VALUES(?,?,?,?,?)", (key, len(payload), 0, digest, payload))
        self.pack.execute("INSERT INTO members VALUES(?,?,?)", (key, "metadata_json", metadata))
        self.pack.commit()
        self.catalog.execute("INSERT INTO chunk_locations VALUES(?, 'test.sqlite')", (key,))
        self.catalog.commit()
        if loose:
            path.write_bytes(payload)
        return key, len(payload)

    def test_archive_distinguishes_exact_payloads_keys_and_alternative_orbits(self):
        key_a, _ = self.add_chunk("a", ["shared", "ic-1"], loose=True)
        key_b, _ = self.add_chunk("b", ["shared", "ic-2"], payload_tag="different")
        _, copy_size = self.add_chunk("copy", ["shared", "ic-1"])
        result = inspect_archives(self.root, 2, {key_a: 2, key_b: 1})
        self.assertEqual(result["stored_orbit_keys"], 3)
        self.assertEqual(result["stored_orbit_rows"], 6)
        self.assertEqual(result["loose_paths_also_packed"], 1)
        self.assertEqual(result["repeated_stored_orbit_keys"], 2)
        self.assertEqual(result["additional_rows_with_repeated_orbit_key"], 3)
        self.assertEqual(result["additional_identical_packed_payloads"], 1)
        self.assertEqual(result["additional_identical_packed_payload_bytes"], copy_size)
        self.assertEqual(len(result["repeated_orbit_examples"]), 2)
        refs = result["chunks_with_repeated_keys_by_index_references"]
        self.assertEqual(refs["some_canonical_rows"], 1)
        self.assertEqual(refs["no_canonical_rows_but_listed_in_status"], 1)

    def test_scheduler_counts_reused_members_and_only_overlapping_running_chunks(self):
        path, _ = self.add_chunk("a", ["published", "other-ic"])
        db = self.connect("job_manager/state.sqlite", """
            CREATE TABLE sweep_points(orbit_key TEXT PRIMARY KEY,sample_count INTEGER,chunk_path TEXT);
            CREATE TABLE sweep_members(sweep_id TEXT,point INTEGER,orbit_key TEXT);
            CREATE TABLE campaign_chunks(campaign_id TEXT,first_point INTEGER,point_count INTEGER,job_id TEXT);
            CREATE TABLE jobs(id TEXT,status TEXT);
            INSERT INTO sweep_members VALUES
                ('a',0,'published'),('b',0,'published'),('a',1,'future'),
                ('b',1,'future'),('b',2,'other-ic');
            INSERT INTO campaign_chunks VALUES ('a',0,2,'job-a'),('b',0,2,'job-b'),('b',2,1,'job-c');
            INSERT INTO jobs VALUES ('job-a','running'),('job-b','running'),('job-c','queued');
        """)
        db.executemany("INSERT INTO sweep_points VALUES(?,4,?)",
                       [("published", path), ("other-ic", path)])
        db.commit()
        report, canonical = scheduler_audit(self.root)
        self.assertEqual(report["indexed_samples"], 8)
        self.assertEqual(report["additional_sweep_memberships"], 2)
        self.assertEqual(report["shared_unpublished_orbit_keys"], 1)
        self.assertEqual(report["unpublished_orbits_in_multiple_running_chunks"], 1)
        self.assertEqual(canonical[path], 2)

    def test_retirement_checks_dependencies_again_and_restores_exact_copy(self):
        key, _ = self.add_chunk("a", ["published"], loose=True)
        loose = self.root / key
        contents = loose.read_bytes()

        retire_loose(self.root, dry_run=True)
        self.assertTrue(loose.exists())
        with patch("pack_sweep_chunks.protected_chunks", side_effect=[(set(), set()), ({"a"}, set())]):
            retire_loose(self.root, dry_run=False)
        self.assertTrue(loose.exists())

        retire_loose(self.root, dry_run=False)
        self.assertFalse(loose.exists())
        restore_chunk(self.root, key)
        self.assertEqual(loose.read_bytes(), contents)

    def test_bad_checksum_prevents_all_retirements(self):
        good, _ = self.add_chunk("a", ["published"], loose=True)
        bad, _ = self.add_chunk("b", ["bad"], loose=True)
        (self.root / bad).write_bytes(b"modified")
        with self.assertRaisesRegex(RuntimeError, "verified central copy"):
            retire_loose(self.root, dry_run=False)
        self.assertTrue((self.root / good).is_file())


if __name__ == "__main__":
    unittest.main()
