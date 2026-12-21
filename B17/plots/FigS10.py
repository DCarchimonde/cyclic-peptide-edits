"""FigS10. Transfer across six endpoints. See Data_Map.csv for source files."""

from _render import get_inputs, finish
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import csv

INPUTS = get_inputs("FigS10")
ACCENT = "#007678"
FONT_SCALE = 1.0


E = INPUTS / "extension/E17"


def read(n):
    with (E / n).open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))


ink = "#16364d"
grey = "#4b687e"
sky = "#4bafbb"
navy = "#325989"
teal = ACCENT
warm = "#bf5330"
ochre = "#e59b50"
line = "#d3e4e9"
plt.rcParams.update(
    {
        "font.family": "DejaVu Sans",
        "font.size": 9.5,
        "text.color": ink,
        "axes.edgecolor": line,
        "axes.linewidth": 0.75,
        "axes.labelcolor": grey,
        "xtick.color": grey,
        "ytick.color": grey,
        "xtick.major.size": 2.5,
        "ytick.major.size": 2.5,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "pdf.fonttype": 42,
        "savefig.dpi": 170,
        "legend.frameon": False,
    }
)


def tag(a, c, t):
    a.text(-0.07, 1.09, c, color=teal, fontsize=13, fontweight="bold", transform=a.transAxes)
    a.text(0.012, 1.09, t, color=ink, fontsize=10.5, fontweight="bold", transform=a.transAxes)


def style(a, axis="x"):
    a.grid(axis=axis, color=line, lw=0.65)
    a.set_axisbelow(True)


pol = {(r["panel"], r["policy"]): r for r in read("bridge/policies.csv")}
K = ["EC218", "EC235", "EC3979", "EC4616", "AqSol", "LogD"]
kn = ["EC50 · 218", "EC50 · 235", "EC50 · 3979", "EC50 · 4616", "Solubility", "Log D"]
f = plt.figure(figsize=(8.45, 3.48))
for i, (key, title, unit, xlim) in enumerate(
    [
        ("dRscaled", "Mean regret", "Change in scale units", (-0.077, 0.068)),
        ("dH", "Exact hits", "Change (pp)", (-9.8, 16.2)),
        ("M", "Least gain", "Standardized gain", (-0.225, 0.075)),
    ]
):
    x = f.add_axes([0.15 + 0.286 * i, 0.225, 0.25, 0.56])
    style(x)
    if i == 0:
        x.set_yticks(range(6), kn)
    else:
        x.set_yticks([])
    x.tick_params(axis="y", length=0)
    tag(x, "abc"[i], title)
    x.axvline(0, color=grey, lw=0.85)
    for j, k in enumerate(K):
        vals = [float(pol[k, p][key]) * (100 if i == 1 else 1) for p in ["new", "imported"]]
        if max(vals) > xlim[1] or min(vals) < xlim[0]:
            print("check scale", key, vals)
        x.plot(vals, [j, j], color="#9ab4be", lw=1.4)
        x.scatter(
            vals[0], j, s=40, marker="o", color=teal, zorder=3, edgecolor="white", linewidth=0.4
        )
        x.scatter(
            vals[1], j, s=38, marker="D", color=ochre, zorder=4, edgecolor="white", linewidth=0.6
        )
    x.set(xlim=xlim, ylim=(5.5, -0.5), xlabel=unit)
f.legend(
    handles=[
        Line2D([0], [0], marker="o", color=teal, ls="", label="Local prices"),
        Line2D([0], [0], marker="D", color=ochre, ls="", label="Transferred Papp prices"),
    ],
    ncol=2,
    loc="upper center",
    bbox_to_anchor=(0.53, 1.02),
)

finish(f, "FigS10", FONT_SCALE)
