"""Draw the figures of the README and of the specification.

Run the baseline case first (see rockfall/README.md), then:
    pip install matplotlib numpy vtk
    python3 rockfall/scripts/plot_overview.py
"""
import gzip
import json
import subprocess
import sys
import tempfile
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from vtk import vtkXMLPolyDataReader
from vtk.util.numpy_support import vtk_to_numpy

ROOT = Path(__file__).resolve().parent.parent
CASE = ROOT / "cases" / "no_contact_baseline"
FIGURES = ROOT / "doc" / "figures"
BLUE, ORANGE, INK, GREY, GRID = "#257de0", "#f47230", "#191919", "#666666", "#e4e3df"
plt.rcParams.update({"font.size": 10, "axes.edgecolor": GREY, "text.color": INK,
                     "axes.labelcolor": INK, "xtick.color": GREY, "ytick.color": GREY,
                     "axes.spines.top": False, "axes.spines.right": False, "svg.fonttype": "path"})

# Values of the baseline case (make_case.py and config.json)
THETA, G, DT, RAMP = np.radians(30), 9.81, 5.0e-5, 0.1


def arrow(ax, start, vector, color, label="", offset=(0, 0), width=1.8):
    end = np.add(start, vector)
    ax.annotate("", xy=end, xytext=start,
                arrowprops=dict(arrowstyle="-|>", color=color, lw=width, shrinkA=0, shrinkB=0))
    ax.text(*(end + np.array(offset)), label, ha="center", va="center")


def problem():
    """The block on the slope, and the same physics with a flat surface and tilted gravity."""
    fig, axes = plt.subplots(1, 2, figsize=(9, 3.4))
    c, s = np.cos(THETA), np.sin(THETA)
    for ax, tilted in zip(axes, (True, False)):
        turn = np.array([[c, s], [-s, c]]) if tilted else np.eye(2)  # downhill is to the right
        shape = lambda pts: np.array(pts) @ turn.T
        ax.fill(*shape([(0, 0), (4, 0), (4, -0.5), (0, -0.5)]).T, color=ORANGE, alpha=0.35, lw=0)
        ax.fill(*shape([(1, 0), (2, 0), (2, 0.5), (1, 0.5)]).T, color=BLUE, alpha=0.6, lw=0)
        centre, foot = turn @ (1.5, 0.25), turn @ (1.5, 0.0)
        gravity = np.array([0, -1.0]) if tilted else np.array([s, -c])
        arrow(ax, centre, 0.9 * gravity, INK, "g", 0.15 * gravity)
        arrow(ax, foot, turn @ (0, 0.95), GREY, "normal force", turn @ (0, 0.14))
        arrow(ax, foot, turn @ (-0.85, 0), GREY, "friction", turn @ (-0.38, 0.13))
        ax.text(*(turn @ (3.3, -0.25)), "slope", ha="center", va="center",
                rotation=-30 if tilted else 0)
        ax.set(aspect="equal", xlim=(-0.4, 4.1), ylim=(-2.6, 1.0) if tilted else (-1.9, 1.7))
        ax.axis("off")
        ax.set_title("The problem: a slope at angle θ" if tilted else
                     "First tests: flat surface, gravity tilted by θ", fontsize=11)
    fig.tight_layout()
    fig.savefig(FIGURES / "problem.png", dpi=200)


def contact_node():
    """Velocities at one shared grid node, computed with the formulas of the specification."""
    mu, m1, m2 = 0.4, 1.0, 1.0
    v1, v2 = np.array([1.5, -0.7]), np.array([0.0, 0.3])  # block, slope
    n = np.array([0.0, -1.0])                              # out of the block, into the slope
    vcm = (m1 * v1 + m2 * v2) / (m1 + m2)

    def correct(v, normal):
        d = v - vcm
        dn = d @ normal
        dt = d - dn * normal
        return v - dn * normal - dt / np.linalg.norm(dt) * min(np.linalg.norm(dt), mu * max(dn, 0))

    after = correct(v1, n), correct(v2, -n)
    fig, axes = plt.subplots(1, 2, figsize=(9, 2.9), sharex=True, sharey=True)
    for ax, (a, b), title in zip(axes, ((v1, v2), after),
                                 ("Before: the bodies move into each other",
                                  "After: same normal velocity, reduced sliding")):
        ax.fill_between([-1, 2.4], 0, 1.1, color=BLUE, alpha=0.12, lw=0)
        ax.fill_between([-1, 2.4], -1.1, 0, color=ORANGE, alpha=0.12, lw=0)
        arrow(ax, (0, 0), a, BLUE, "block", (0.3, 0.02), 2.4)
        arrow(ax, (0, 0), b, ORANGE, "slope", (-0.32, 0.08 if b[1] > 0 else -0.08), 2.4)
        ax.plot(0, 0, "o", color=INK, ms=7)
        ax.set(xlim=(-1, 2.4), ylim=(-1.1, 1.1), aspect="equal")
        ax.set_title(title, fontsize=11)
        ax.axis("off")
    fig.tight_layout()
    fig.savefig(FIGURES / "contact_node.png", dpi=200)


def cases():
    """Particles at the start of four tests, and the direction of gravity."""
    fig, axes = plt.subplots(2, 2, figsize=(9, 6), sharex=True, height_ratios=(1, 2.2))
    titles = {"V5": "V2 to V6, except V3: in contact (V2: vertical g)",
              "V3": "V1, V3: the block falls on a flat surface",
              "V7_slide": "V7: in contact, real slope", "V8": "V8: the block falls on a real slope"}
    for ax, (name, title) in zip(axes.flat, titles.items()):
        with tempfile.TemporaryDirectory() as folder:
            subprocess.run([sys.executable, ROOT / "scripts/make_case.py", folder, "--test", name],
                           check=True, stdout=subprocess.DEVNULL)
            with gzip.open(Path(folder) / "DATA.json.gz") as f:
                data = json.load(f)
        x, y, body = np.array(data["x"]), np.array(data["y"]), np.array(data["iprops"]["body"])
        for b, colour in ((0, ORANGE), (1, BLUE)):
            ax.plot(x[body == b], y[body == b], ".", color=colour, ms=0.8, rasterized=True)
        gravity = np.array([data["dprops"]["b_x_p"][0], data["dprops"]["b_y_p"][0]]) / G
        top = data["grid_properties"]["ny"] * data["grid_properties"]["hy"]
        arrow(ax, (3.2, top - 0.15), 0.5 * gravity, INK, "g", 0.12 * gravity)
        ax.set(aspect="equal", xlim=(0, 4), ylim=(0, top), ylabel="y [m]")
        ax.set_title(title, loc="left", fontsize=11)
    for ax in axes[1]:
        ax.set_xlabel("x [m]")
    fig.tight_layout()
    fig.savefig(FIGURES / "cases.png", dpi=150)


def exact_displacement(t, acceleration):
    """Displacement from rest when gravity grows linearly during RAMP and is constant after."""
    after = t - RAMP
    return acceleration * np.where(t < RAMP, t**3 / (6 * RAMP),
                                   RAMP**2 / 6 + RAMP / 2 * after + after**2 / 2)


def baseline():
    """What the original solver does with a block on a slope, against the exact motion."""
    runs = sorted(CASE.glob("RUN_*"))
    if not runs:
        raise SystemExit(f"No run found in {CASE}: run the baseline case first.")
    times, moved = [], []
    for path in sorted(runs[-1].glob("particles_time_*.vtp")):
        reader = vtkXMLPolyDataReader()
        reader.SetFileName(str(path))
        reader.Update()
        data = reader.GetOutput()
        points = vtk_to_numpy(data.GetPoints().GetData())
        ux = vtk_to_numpy(data.GetPointData().GetArray("ux_p"))
        if not times:
            block = points[:, 1] > 0.5  # at the start the block is above the layer
            first = points
        times.append(int(path.stem.split("_")[-1]) * DT)
        moved.append(ux[block].mean())
    t = np.linspace(0, times[-1], 200)
    print(f"block displacement at t = {times[-1]:.2f} s: original solver {moved[-1]:.2e} m, "
          f"exact without friction {exact_displacement(t, G * np.sin(THETA))[-1]:.3f} m")

    fig, (view, ax) = plt.subplots(1, 2, figsize=(11, 3.6), width_ratios=(1, 1.15))
    for body, colour in ((~block, ORANGE), (block, BLUE)):
        view.plot(*points[body].T, ".", color=colour, ms=1.5)
    left, right = first[block, 0].min(), first[block, 0].max()
    shift = exact_displacement(t, G * np.sin(THETA))[-1]
    view.plot([left + shift, right + shift, right + shift, left + shift, left + shift],
              [0.5, 0.5, 1.0, 1.0, 0.5], "--", color=INK, lw=1.2)
    view.text(right + shift + 0.05, 0.85, "where it should be\nwithout friction", va="center")
    view.set(aspect="equal", xlim=(0, 4), ylim=(0, 1.5), xlabel="x [m]", ylabel="y [m]")
    view.set_title(f"Particles after {times[-1]:.1f} s", loc="left", fontsize=11)
    ax.grid(color=GRID, lw=0.8)
    ax.set_axisbelow(True)
    for mu, style in ((0.0, "-"), (0.3, "--")):
        a = G * (np.sin(THETA) - mu * np.cos(THETA))
        x = exact_displacement(t, a)
        ax.plot(t, x, style, color=GREY, lw=2)
        ax.text(t[-1] + 0.008, x[-1], "exact, no friction" if mu == 0 else f"exact, μ = {mu}",
                va="center")
    ax.plot(times, moved, "o-", color=BLUE, lw=2, ms=5)
    ax.text(t[-1] + 0.008, moved[-1], "original solver", va="center")
    ax.set(xlabel="time [s]", ylabel="distance moved by the block [m]", xlim=(0, times[-1] * 1.28))
    ax.set_title("Without contact the block never slides (θ = 30°)", loc="left", fontsize=11)
    fig.tight_layout()
    fig.savefig(FIGURES / "baseline.png", dpi=200)


FIGURES.mkdir(parents=True, exist_ok=True)
problem()
contact_node()
cases()
baseline()
