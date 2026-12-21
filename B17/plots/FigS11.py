"""FigS11. Two comparisons on 19 targets. See Data_Map.csv for source files."""

from _render import get_inputs, finish
import json
import csv
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator

INPUTS = get_inputs("FigS11")
ACCENT = "#007e80"
FONT_SCALE = 1.0


B = INPUTS / "extension/R13/bench"


def read(fn):
    with (B / "summary" / (fn + ".csv")).open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))


def data(fn):
    return json.loads((B / fn).read_bytes())


ink = "#16374c"
grey = "#4f6c7c"
line = "#d5e4e8"
sea = ACCENT
sky = "#4abfc2"
navy = "#2e5b89"
fire = "#ba572f"
sun = "#efa66c"
plt.rcParams.update(
    {
        "font.size": 9.3,
        "font.family": "DejaVu Sans",
        "text.color": ink,
        "xtick.color": grey,
        "ytick.color": grey,
        "axes.labelcolor": grey,
        "axes.edgecolor": line,
        "axes.spines.right": False,
        "axes.spines.top": False,
        "axes.linewidth": 0.8,
        "xtick.major.size": 2.6,
        "ytick.major.size": 2.6,
        "legend.frameon": False,
        "pdf.fonttype": 42,
        "savefig.dpi": 185,
        "svg.fonttype": "none",
    }
)


def tag(a, x, s):
    a.text(
        -0.105,
        1.105,
        x,
        weight="bold",
        fontsize=13,
        transform=a.transAxes,
        color=sea,
        va="baseline",
    )
    a.text(0.004, 1.105, s, weight="bold", fontsize=10.7, transform=a.transAxes, va="baseline")


def draw(a, axis="y"):
    a.set_axisbelow(True)
    a.grid(axis=axis, color=line, alpha=0.77, linewidth=0.6)


pol = {(a["id"], a["policy"]): a for a in read("policies")}
f = plt.figure(figsize=(8.4, 4.25))
a = f.add_axes([0.153, 0.165, 0.362, 0.708])
b = f.add_axes([0.653, 0.165, 0.316, 0.708])
K = sorted(
    [k for k, m in pol if m == "new" and k.startswith("CHEMBL")],
    key=lambda k: float(pol[k, "new"]["least"]),
)
tag(a, "a", "Least gain over Top two")
draw(a, "x")
z = np.array([float(pol[k, "new"]["least"]) for k in K])
col = np.where(z < 0, fire, sea)
a.hlines(range(len(K)), 0, z, color=col, lw=1.1)
a.scatter(z, range(len(K)), s=26, c=col, ec="white", lw=0.45, zorder=5)
a.axvline(0, color=grey, lw=0.85)
a.set(
    xlim=(-0.344, 0.136),
    ylim=(-0.65, 18.7),
    yticks=range(len(K)),
    yticklabels=K,
    xlabel="Standardized least gain",
    xticks=[-0.3, -0.2, -0.1, 0, 0.1],
)
a.tick_params(axis="y", labelsize=8.2, length=0)
a.text(0.02, 0.905, "14 positive", color=sea, weight="bold", transform=a.transAxes)
a.text(0.02, 0.83, "5 negative", color=fire, weight="bold", transform=a.transAxes)
a.text(0.02, 0.70, "Equal-target mean", color=grey, transform=a.transAxes)
a.text(0.02, 0.625, f"{z.mean():+.4f}", color=ink, weight="bold", transform=a.transAxes)
tag(b, "b", "Flexible versus Whole")
draw(b, "both")
dx, dy = np.array(
    [
        [float(pol[k, "mean"][m]) - float(pol[k, "whole"][m]) for m in ("regret", "hit_rate")]
        for k in K
    ]
).T
dy *= 100
assert sum((dx < 0) & (dy < 0)) == 13
xl = min(dx) - 0.01
xr = max(dx) + 0.01
yl = min(dy) - 3
yr = max(dy) + 3
b.fill_between([xl, 0], yl, 0, color="#e3f5f3")
b.axvline(0, color=grey, lw=0.85)
b.axhline(0, color=grey, lw=0.85)
b.scatter(
    dx,
    dy,
    s=39,
    color=np.where((dx < 0) & (dy < 0), sea, navy),
    lw=0.6,
    ec="white",
    zorder=4,
    alpha=0.93,
)
b.set(
    xlabel="Change in mean regret (pKi)",
    ylabel="Change in exact hits (pp)",
    xlim=(xl, xr),
    ylim=(yl, yr),
)
b.xaxis.set_major_locator(MaxNLocator(4))
b.text(
    0.05,
    0.235,
    "13 of 19 targets",
    color=sea,
    weight="bold",
    transform=b.transAxes,
    bbox=dict(fc="white", alpha=0.9, ec="none", pad=1.5),
)

finish(f, "FigS11", FONT_SCALE)
