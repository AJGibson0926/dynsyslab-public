"""Thin native adapters for cascades, band merges, forced periodic orbits and stroboscopic maps.

Every function runs one operation of the compiled analytic query (docs/architecture/FORCED_PERIODIC_ORBITS.md,
MAP_RENORMALIZATION.md) and returns its report. `sweep_clock` writes the marks the Viewer draws on a
bifurcation diagram.
"""
from __future__ import annotations

from collections.abc import Mapping
import json
import os
from pathlib import Path
import subprocess
import tempfile
from typing import Any

from .periodic import _query
from .workflow import installation_root

_RESULTS = {
    "flip_cascade": "dynsyslab.flip-cascade/v1",
    "band_merges": "dynsyslab.band-merges/v1",
    "map_cascade": "dynsyslab.map-cascade/v1",
    "forced_orbit": "dynsyslab.forced-orbits/v1",
    "certify_flips": "dynsyslab.certified-flips/v1",
    "stroboscopic_map": "dynsyslab.stroboscopic-map/v1",
}


def _run(operation: str, request: Mapping[str, Any], executable: str | Path | None, timeout: float) -> dict[str, Any]:
    return _query("analytic", {**dict(request), "operation": operation}, "dynsyslab.analytic-query/v1",
                  _RESULTS[operation], executable, timeout)


def flip_cascade(request: Mapping[str, Any], *, executable: str | Path | None = None,
                 timeout: float = 1800) -> dict[str, Any]:
    """Period doublings of a driven system by continuation (numerical, not a certificate)."""
    return _run("flip_cascade", request, executable, timeout)


def band_merges(request: Mapping[str, Any], *, executable: str | Path | None = None,
                timeout: float = 1800) -> dict[str, Any]:
    """Band merges and crises as tangencies: homoclinic (the merge to O(b_k)) or, exactly, heteroclinic.

    Pass a flip_cascade report as `cascade` (with `levels`) to locate the merges its orbits leave behind; ``"tangency":
    "heteroclinic"`` (or ``"both"``) locates W^u(P_k) against W^s(Q_(k-1)) (MAP_RENORMALIZATION.md).
    """
    return _run("band_merges", request, executable, timeout)


def map_cascade(request: Mapping[str, Any], *, executable: str | Path | None = None,
                timeout: float = 1800) -> dict[str, Any]:
    """Flips, superstable parameters and merges of a unimodal interval map."""
    return _run("map_cascade", request, executable, timeout)


def forced_orbit(request: Mapping[str, Any], *, executable: str | Path | None = None,
                 timeout: float = 1800) -> dict[str, Any]:
    """Periodic orbits of any stability by multiple shooting."""
    return _run("forced_orbit", request, executable, timeout)


def stroboscopic_map(request: Mapping[str, Any], *, executable: str | Path | None = None,
                     timeout: float = 36000) -> dict[str, Any]:
    """P^N, and DP^N with ``monodromy=True``, at a batch of points in one process (FORCED_PERIODIC_ORBITS.md)."""
    return _run("stroboscopic_map", request, executable, timeout)


def certify_flips(request: Mapping[str, Any], *, executable: str | Path | None = None,
                  timeout: float = 7200) -> dict[str, Any]:
    """Interval proofs of the first flips of the driven pendulum."""
    return _run("certify_flips", request, executable, timeout)


def sweep_clock(report: Mapping[str, Any], archive_root: str | Path, *, scale: float = 1.0,
                executable: str | Path | None = None, timeout: float = 120) -> None:
    """Store the flips and merges of a flip_cascade or band_merges report as the archive's clock marks.

    `scale` divides the driver amplitude into the sweep's axis coordinate.
    """
    cli = Path(executable) if executable else installation_root() / "bin" / (
        "dynsyslab-cli.exe" if os.name == "nt" else "dynsyslab-cli")
    with tempfile.TemporaryDirectory(prefix="dynsyslab-clock-") as temporary:
        path = Path(temporary) / "report.json"
        path.write_text(json.dumps(dict(report), allow_nan=False), encoding="utf-8")
        result = subprocess.run([str(cli), "sweep", "clock", str(path), "--scale", repr(scale),
                                 "--archive-root", str(archive_root)], capture_output=True, text=True,
                                encoding="utf-8", timeout=timeout)
    if result.returncode:
        raise RuntimeError(result.stderr.strip() or result.stdout.strip())
