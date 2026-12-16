"""Publish complete Viewer fits through the archive packer."""

from pathlib import Path
import os
import sqlite3
import struct
from contextlib import closing


HEADER = struct.Struct("<4Q8dIII4xd")
ACCUMULATION = struct.Struct("<4Q")
TILES = {str(tile) for tile in range(4)} | {f"12-{tile}" for tile in range(12)}
MAX_BYTES = 48 * 1024 * 1024


def overview_files():
    local = os.environ.get("LOCALAPPDATA")
    if local:
        yield from (Path(local) / "DynSysLab" / "Viewer" / "sweep-overviews-v1").glob("*.bin")


def read_overview(path, archive_root):
    try:
        with path.open("rb") as stream:
            stat = os.fstat(stream.fileno())
            if not HEADER.size <= stat.st_size <= MAX_BYTES:
                return
            prefix = stream.read(HEADER.size)
            version, length, visible, layers, *projection = HEADER.unpack(prefix)
            width, height = projection[8:10]
            if version not in (1, 2) or not 0 < length <= 8192 or not visible or not layers & 1 or layers >= 32:
                return
            if width <= 0 or height <= 0 or width * height > 2 * 1024 * 1024:
                return
            key_bytes = stream.read(length)
            source, sep, view = key_bytes.decode("utf-8").partition("|")
            _, tile, number = view.rpartition("|fit-tile-")
            if not sep or (tile and number not in TILES):
                return
            relative = Path(source).resolve().relative_to(archive_root)
            if len(relative.parts) != 3 or relative.parts[0] != "sweeps" or relative.name != "status.json":
                return
            pixels = width * height
            base = HEADER.size + length + pixels * layers.bit_count() * 4
            remainder = stat.st_size - base
            if remainder not in (0, 8):
                stream.seek(base + 8)
                layout, _, parts, modes = ACCUMULATION.unpack(stream.read(ACCUMULATION.size))
                if layout not in (1, 3) or parts > 1_000_000 or modes >= 32:
                    return
                color_modes = modes.bit_count()
                expected = 8 + ACCUMULATION.size + parts * 8 + pixels * (4 + 12 * color_modes)
                if layout == 3:  # The native cache tracks per-mode part signatures after each RGB layer.
                    expected += parts * 8 * color_modes
                if remainder != expected:
                    return
            elif tile:
                return  # incremental tiles need the saved contributions
            return relative.parts[1], view, stat.st_mtime_ns
    except (FileNotFoundError, UnicodeError, ValueError, struct.error):
        return


def publish_overviews(root, directory, catalog):
    for path in overview_files():
        frame = read_overview(path, root)
        if frame is None:
            continue
        sweep, view, updated = frame
        prefix = f"sweeps/{sweep}/chunks/"
        location = catalog.execute(
            "SELECT file FROM chunk_locations WHERE path>=? AND path<? ORDER BY path LIMIT 1",
            (prefix, prefix[:-1] + "0"),
        ).fetchone()
        if location is None:
            continue
        name = location[0]
        if Path(name).name != name or Path(name).suffix != ".sqlite":
            raise ValueError(f"Invalid archive catalog filename: {name}")
        db = directory / name
        with closing(sqlite3.connect(db, timeout=30)) as connection:
            connection.execute("PRAGMA synchronous=NORMAL")
            connection.execute("""CREATE TABLE IF NOT EXISTS viewer_overviews(
                key TEXT PRIMARY KEY, updated INTEGER NOT NULL, payload BLOB NOT NULL)""")
            key = f"{sweep}|{view}"
            saved = connection.execute("SELECT updated FROM viewer_overviews WHERE key=?", (key,)).fetchone()
            if saved and saved[0] >= updated:
                continue
            try:
                payload = path.read_bytes()
                if path.stat().st_mtime_ns != updated:
                    continue
            except FileNotFoundError:
                continue
            connection.execute("INSERT INTO viewer_overviews VALUES (?,?,?) ON CONFLICT(key) DO UPDATE"
                               " SET updated=excluded.updated,payload=excluded.payload WHERE excluded.updated>updated",
                               (key, updated, payload))
            # Keep each fitted frame together with its incremental tiles.
            connection.execute("""
                DELETE FROM viewer_overviews WHERE key IN (
                    WITH grouped AS (
                        SELECT key, updated, CASE WHEN instr(key, '|fit-tile-') > 0
                            THEN substr(key, 1, instr(key, '|fit-tile-') - 1) ELSE key END AS fit
                        FROM viewer_overviews
                    ), latest AS (
                        SELECT fit FROM grouped GROUP BY fit ORDER BY max(updated) DESC, fit LIMIT 2
                    )
                    SELECT key FROM grouped WHERE fit NOT IN (SELECT fit FROM latest)
                )
            """)
            connection.commit()
