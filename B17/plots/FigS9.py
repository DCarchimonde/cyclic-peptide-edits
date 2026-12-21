"""FigS9. Prices and realized gains. See Data_Map.csv for source files."""

from _render import get_inputs, finish
import json
import csv
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

INPUTS = get_inputs("FigS9")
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


move = read("movement")


def get(n):
    return [i for i in move if i["id"] == n and i["policy"] == "new"]


f = plt.figure(figsize=(8.4, 3.12))
a = f.add_axes([0.084, 0.214, 0.372, 0.628])
b = f.add_axes([0.584, 0.214, 0.389, 0.628])
q = data("plans/ExternalPapp.json")
tag(a, "a", "Prices fitted on development data")
draw(a)
for cost, color, txt in [(True, fire, "Skip"), (False, sea, "Expand")]:
    arr = sorted(
        [
            (abs(v["nominal"]), v["point_price"], v["stress_price"])
            for row in q["actions"]
            for v in (row[:1] if cost else row[2:])
        ]
    )
    u, p, w = np.array(arr).T
    a.plot(u, p, "--", lw=1.35, color=color)
    a.plot(u, w, lw=1.8, color=color)
    a.scatter(u, w, s=4, c=color, zorder=4, linewidths=0)
a.axhline(1, color=grey, lw=0.9, ls=":")
a.text(0.366, 1.38, "Expand", ha="center", color=sea, weight="bold", fontsize=9)
a.text(0.35, 0.50, "Skip", color=fire, weight="bold", fontsize=9)
a.set(
    xlim=(0, 0.45),
    ylim=(0.43, 2),
    xlabel="Forecast magnitude (scale units)",
    ylabel="Multiplier",
    yticks=[0.5, 1, 1.5, 2],
)
a.legend(
    handles=[
        Line2D([0], [0], color=ink, ls="--", label="Point"),
        Line2D([0], [0], color=ink, label="Stressed"),
    ],
    loc="upper left",
    ncol=2,
    fontsize=8.4,
    columnspacing=1,
    borderaxespad=0.12,
)
tag(b, "b", "What each list gained and lost")
draw(b)
cols = [
    ("forecast_gain", "Forecast", "#a9c4ce"),
    ("stressed", "Stressed", navy),
    ("actual_gain", "Observed", sea),
]
for j, (key, label, color) in enumerate(cols):
    vals = [
        abs(sum(float(i[key]) for i in get(n) if i["change"] == act))
        for n in ["Papp", "ExternalPapp"]
        for act in ["skip", "expand"]
    ]
    b.bar(np.arange(4) + 0.24 * (j - 1), vals, width=0.22, color=color, label=label)
b.axvline(1.5, color=line, lw=1)
b.set(
    xticks=range(4),
    xticklabels=["Cost", "Gain", "Cost", "Gain"],
    ylim=(0, 11.4),
    ylabel="Total magnitude",
    yticks=[0, 2, 4, 6, 8, 10],
)
b.text(0.5, -2.27, "Replay", ha="center", weight="bold", fontsize=9.2)
b.text(2.5, -2.27, "External", ha="center", weight="bold", fontsize=9.2)
b.legend(
    fontsize=8.4,
    loc="upper center",
    ncol=3,
    handlelength=1.0,
    columnspacing=0.75,
    borderaxespad=0.18,
    handletextpad=0.4,
)

finish(f, "FigS9", FONT_SCALE)
