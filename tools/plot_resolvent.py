"""Render publication panels from the native Viewer resolvent mesh and annotations."""
import argparse
import json
import subprocess
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patheffects as effects
from matplotlib.colors import LogNorm
from matplotlib.ticker import MaxNLocator
from mpl_toolkits.mplot3d import proj3d
import numpy as np


def viewer_snapshot(viewer_cli, source):
    """Ask Viewer to sample the native plot contract and export both meshes."""
    process = subprocess.run(
        [viewer_cli, "inspect", "--source", str(source.resolve()), "--view", "resolvent_plot", "--samples"],
        capture_output=True, text=True, encoding="utf-8", check=False,
    )
    if process.returncode:
        raise SystemExit(process.stderr.strip() or process.stdout.strip())
    return json.loads(process.stdout)


def surface(ax, data, cap, overview, *, top_down=False):
    mesh, circle, *levels = data["traces"]
    shape = tuple(int(n) for n in mesh["z_shape"])
    x, y, gain = (np.asarray(mesh[key], dtype=float).reshape(shape) for key in ("x", "y", "z"))
    # Keep the same geometric units on the complex plane axes.
    if overview:
        limit = 1.029 * max(abs(x).max(), abs(y).max())
        x0, x1, y0, y1 = -limit, limit, -limit, limit
    else:
        x0, x1 = x.min(), x.max()
        y0, y1 = y.min(), y.max()
    ax.set_proj_type("ortho")
    color_values = np.asarray(mesh.get("color_values", []), dtype=float)
    normalized = (color_values.reshape(shape) if color_values.size == gain.size
                  else LogNorm(max(1, cap / 100), cap, clip=True)(gain))
    cells = (normalized[:-1, :-1] + normalized[1:, :-1] + normalized[:-1, 1:] + normalized[1:, 1:]) / 4
    colors = plt.get_cmap(mesh.get("color_map", "jet"))(cells)
    opacity = np.asarray(mesh.get("magnitudes", []), dtype=float)
    if opacity.size == gain.size:
        a = opacity.reshape(shape)
        colors[..., 3] = (a[:-1, :-1] + a[1:, :-1] + a[:-1, 1:] + a[1:, 1:]) / 4
    else:
        colors[..., 3] = mesh.get("opacity", .61)
    ax.plot_surface(x, y, gain, facecolors=colors, shade=False, rcount=shape[0], ccount=shape[1],
                    linewidth=0, antialiased=False, zorder=10)
    ax.plot(*(np.asarray(circle[key], dtype=float) for key in ("x", "y", "z")), "--",
            color=circle.get("color", "#a51625"), linewidth=1.9, zorder=2)
    for ring in levels:
        ax.plot(*(ring[key] for key in ("x", "y", "z")),
                color=ring.get("color", "#b9212d"), linewidth=.83, zorder=16)
    ax.set(xlim=(x0, x1), ylim=(y0, y1), zlim=(0, cap), xlabel=r"$\operatorname{Re}z$",
           ylabel=r"$\operatorname{Im}z$", zlabel=data["z_label"])
    if overview:
        ax.xaxis.set_major_locator(MaxNLocator(5))
        ax.yaxis.set_major_locator(MaxNLocator(5))
    else:
        ax.xaxis.set_major_locator(MaxNLocator(4))
        ax.yaxis.set_major_locator(MaxNLocator(5))
    ax.set_zticks(np.linspace(0, cap, 4))
    span = max(x1 - x0, y1 - y0)
    ax.set_box_aspect(((x1 - x0) / span, (y1 - y0) / span, 0.66))
    if top_down:
        ax.view_init(elev=90, azim=-90)
        ax.set_zticks([])
        ax.set_zlabel("")
    else:
        ax.view_init(elev=44 if overview else 59, azim=-52 if overview else -73)
    ax.tick_params(labelsize=9, pad=1)
    for axis in (ax.xaxis, ax.yaxis, ax.zaxis):
        axis.set_pane_color((0.94, 0.96, 0.98, 0.66))


def annotate(ax, marks, *, dots_on_top=False, top_down=False):
    # Base dots are underneath the translucent surface. Labels are packed in
    # two screen-space banks so they stay clear of the resolved spikes.
    coords = [(point["x"], point["y"], point.get("z", 0)) for point in marks]
    points = [proj3d.proj_transform(*coord, ax.get_proj())[:2] for coord in coords]
    colors = [point.get("color", "#a51625") for point in marks]
    dots = ax.scatter(*zip(*coords, strict=True), color=colors,
                      edgecolor="white", linewidth=.36 if top_down else 1.55,
                      s=3.4 if top_down else 86, depthshade=False,
                      zorder=20 if dots_on_top else 3)
    dots.set_clip_on(False)
    projected = ax.transAxes.inverted().transform(ax.transData.transform(points))
    indices = sorted((i for i, point in enumerate(marks) if point.get("label")),
                     key=lambda i: projected[i, 0])
    mid = (len(indices) + 1) // 2
    for bank, left in ((indices[:mid], True), (indices[mid:], False)):
        if not bank:
            continue
        bank.sort(key=lambda i: projected[i, 1])
        step = min(.059, .72 / len(bank))
        ys = [float(np.clip(projected[i, 1], .12, .84)) for i in bank]
        for j in range(1, len(ys)):
            ys[j] = max(ys[j], ys[j - 1] + step)
        if ys[-1] > .84:
            ys = [y - ys[-1] + .84 for y in ys]
        for i, y in zip(bank, ys, strict=True):
            target = (.32 if left else .73, y)
            label = ax.annotate("$" + marks[i]["label"] + "$", points[i],
                                xytext=target, textcoords="axes fraction",
                                ha="right" if left else "left", va="center", color=colors[i],
                                fontsize=11, annotation_clip=False, zorder=25)
            label.set_path_effects([effects.withStroke(linewidth=2.2, foreground="white")])
            ax.annotate("", points[i], xytext=target, textcoords="axes fraction",
                        annotation_clip=False, zorder=4,
                        arrowprops=dict(arrowstyle="-", color=colors[i], linewidth=.82,
                                        shrinkA=0, shrinkB=2, alpha=.86))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--viewer-cli", default="DynSysLabViewerCli.exe")
    parser.add_argument("--camera", choices=("oblique", "top"), default="oblique")
    parser.add_argument("--snapshot", type=Path, help="Reuse a Viewer inspect --samples export.")
    args = parser.parse_args()
    spec = json.loads(args.input.read_text(encoding="utf-8-sig"))
    result = (json.loads(args.snapshot.read_text(encoding="utf-8-sig")) if args.snapshot
              else viewer_snapshot(args.viewer_cli, args.input))
    overview, detail = result["figures"]
    cap = spec.get("height_cap", 250)
    fig = plt.figure(figsize=(15.5, 7.45), dpi=160, facecolor="white")
    axes = fig.subplots(1, 2, subplot_kw={"projection": "3d", "computed_zorder": False})
    fig.subplots_adjust(left=.028, right=.975, top=.86, bottom=.12, wspace=.075)
    fig.text(.055, .958, spec.get("title", "Resolvent plot"), fontsize=23,
             fontweight="bold", color="#203349", va="top")
    fig.text(.056, .897, spec.get("subtitle", ""), fontsize=12, color="#42576c")
    for ax, data, is_overview in zip(axes, (overview, detail), (True, False), strict=True):
        surface(ax, data, cap, is_overview, top_down=args.camera == "top")
    for ax in axes:
        ax.apply_aspect()
    for ax, data, is_overview in zip(axes, (overview, detail), (True, False), strict=True):
        if marks := data.get("annotations"):
            annotate(ax, marks, dots_on_top=is_overview, top_down=args.camera == "top" and not is_overview)
    ring_note = "  ·  Red rings: equal-gain sections" if len(detail["traces"]) > 2 else ""
    fig.text(.056, .065, f"Dashed curve: unit circle{ring_note}  ·  Gain clipped at {cap}",
             fontsize=10.5, color="#42576c")
    args.output.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(args.output)
    print(f"Rendered overview and detail; {len(detail.get('annotations', []))} marked eigenvalues in detail.")


if __name__ == "__main__":
    main()
