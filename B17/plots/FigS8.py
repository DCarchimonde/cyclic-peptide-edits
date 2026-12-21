"""FigS8. Allocation on 68 external groups. See Data_Map.csv for source files."""

from _render import get_inputs, finish
import json
import csv
import numpy as np
import matplotlib.pyplot as plt

INPUTS = get_inputs("FigS8")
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


r = get("ExternalPapp")
f = plt.figure(figsize=(8.4, 5.36))
a = f.add_axes([0.092, 0.61, 0.352, 0.28])
b = f.add_axes([0.581, 0.61, 0.389, 0.28])
c = f.add_axes([0.092, 0.116, 0.878, 0.292])
tag(a, "a", "Allocation of 136 reads")
draw(a, "x")
v = [sum(x["ranks"] == y for x in r) for y in ["skip", "1 2", "1 2 3", "1 2 3 4"]]
a.barh(range(4), v, color=[sun, "#93aab6", sky, sea], height=0.55)
for i, n in enumerate(v):
    a.text(n + 0.8, i, str(n), va="center", fontsize=9.5, weight="bold")
a.set(
    xlim=(0, 44),
    yticks=range(4),
    yticklabels=["Skip", "Top 2", "Top 3", "Top 4"],
    xticks=[0, 10, 20, 30, 40],
    xlabel="Groups",
)
a.invert_yaxis()
tag(b, "b", "Coverage at each tolerance")
draw(b)
z, t = np.array([(float(v["top2"]), float(v["plan"])) for v in r]).T
cx = np.unique(np.r_[0, z, t])
F = lambda q: 100 * np.mean(q[:, None] <= cx, axis=0)
assert np.min(F(t) - F(z)) >= 0
b.fill_between(cx, F(z), F(t), step="post", color="#bee9e4")
for series, name, col in [(z, "Top two", navy), (t, "Calibrated", sea)]:
    b.step(cx, F(series), where="post", color=col, lw=1.8, label=name)
    b.plot(0, F(series)[0], "o", ms=4, color=col, clip_on=False)
b.set(
    xlim=(0, 2.16),
    ylim=(51, 102.5),
    xticks=[0, 0.5, 1, 1.5, 2],
    ylabel="Coverage (%)",
    xlabel="Allowed regret",
    yticks=[60, 70, 80, 90, 100],
)
b.legend(loc="lower right", fontsize=8.8, borderaxespad=0.2)
c.text(-0.042, 1.11, "c", weight="bold", fontsize=13, transform=c.transAxes, color=sea)
c.text(
    0.002,
    1.11,
    "Regret avoided in the 15 groups with a change",
    weight="bold",
    fontsize=10.6,
    transform=c.transAxes,
)
sel = sorted([v for v in r if float(v["actual_gain"]) != 0], key=lambda j: float(j["actual_gain"]))
y = [float(i["actual_gain"]) for i in sel]
cl = [fire if j < 0 else sea for j in y]
draw(c)
c.bar(range(len(y)), y, color=cl, width=0.66)
c.axhline(0, color=ink, lw=0.8)
c.set(
    xticks=range(len(y)),
    xticklabels=[v["group"] for v in sel],
    xlim=(-0.6, 14.6),
    ylim=(-0.44, 2.36),
    xlabel="Assay–scaffold group ID",
    ylabel="Top two − calibrated",
    yticks=[0, 1, 2],
)
c.text(0.013, 0.82, "4 losses after skipping", color=fire, weight="bold", transform=c.transAxes)
c.text(0.013, 0.64, "11 gains after expansion", color=sea, weight="bold", transform=c.transAxes)
c.text(0.013, 0.46, "53 unchanged groups omitted", color=grey, transform=c.transAxes)
for i in [0, 14]:
    c.text(
        i,
        y[i] + (0.09 if i else 0.45),
        f"{y[i]:+.2f}".replace("-", "−"),
        ha="center",
        color=cl[i],
        weight="bold",
        fontsize=9,
    )

finish(f, "FigS8", FONT_SCALE)
