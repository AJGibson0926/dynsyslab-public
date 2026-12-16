import sys
import tempfile
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from sweep_archive_overviews import ACCUMULATION, HEADER, read_overview


class OverviewFileTest(unittest.TestCase):
    def setUp(self):
        temporary = tempfile.TemporaryDirectory()
        self.addCleanup(temporary.cleanup)
        self.root = Path(temporary.name).resolve()
        self.file = self.root / "overview.bin"

    def write(self, header_version, view, remainder=b""):
        source = self.root / "sweeps" / "example" / "status.json"
        key = f"{source}|{view}".encode()
        header = HEADER.pack(header_version, len(key), 10, 1, *([0, 1, 0, 1] * 2), 2, 2, 0, 0)
        self.file.write_bytes(header + key + bytes(16) + remainder)

    def test_accepts_preview_headers_and_legacy_accumulation(self):
        self.write(1, "sweep_composite")
        self.assertEqual(read_overview(self.file, self.root)[:2], ("example", "sweep_composite"))
        self.write(2, "sweep_composite", bytes(8))
        self.assertEqual(read_overview(self.file, self.root)[:2], ("example", "sweep_composite"))
        version_one = bytes(8) + ACCUMULATION.pack(1, 0, 2, 1) + bytes(16 + 16 + 48)
        self.write(2, "sweep_composite|fit-tile-0", version_one)
        self.assertEqual(read_overview(self.file, self.root)[:2], ("example", "sweep_composite|fit-tile-0"))

    def test_version_three_requires_per_mode_signatures(self):
        view = "sweep_composite|fit-tile-2"
        header = bytes(8) + ACCUMULATION.pack(3, 0, 2, 5)
        density = bytes(16 + 16)
        color = bytes(48 + 16)
        self.write(2, view, header + density + color + color)
        self.assertEqual(read_overview(self.file, self.root)[:2], ("example", view))
        self.write(2, view, header + density + color + color[:-8])
        self.assertIsNone(read_overview(self.file, self.root))


if __name__ == "__main__":
    unittest.main()
