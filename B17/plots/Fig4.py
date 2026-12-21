"""Fig4. Cyclic peptide edits and double-edit outcomes. See Data_Map.csv for source files."""

from _render import get_inputs, finish
import json
from fontTools.pens.basePen import BasePen
from fontTools.svgLib.path import parse_path
import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.path import Path as MPath
from matplotlib.patches import Ellipse, PathPatch, Rectangle, FancyArrowPatch
from matplotlib.colors import LinearSegmentedColormap, PowerNorm
from matplotlib.lines import Line2D
import pandas as pd
import numpy as np

INPUTS = get_inputs("Fig4")
ACCENT = "#007E83"
FONT_SCALE = 1.0


data = INPUTS / "initial/data/f1"


ink, teal, cyan, blue, rust, violet, grid = (
    "#14344A",
    ACCENT,
    "#50B8C8",
    "#3C6FA3",
    "#DE7149",
    "#8068A7",
    "#E2EDF0",
)
muted = "#50697A"
tone = ["#9C4324", teal, muted]
mpl.rcParams.update(
    {
        "font.size": 8,
        "font.family": "DejaVu Sans",
        "text.color": ink,
        "axes.labelcolor": ink,
        "axes.labelsize": 8.5,
        "xtick.color": muted,
        "ytick.color": muted,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.edgecolor": "#AEBFCA",
        "axes.linewidth": 0.65,
        "xtick.major.size": 2,
        "ytick.major.size": 2,
        "pdf.fonttype": 42,
        "axes.titleweight": "bold",
        "axes.titlecolor": ink,
        "axes.titlesize": 9.2,
        "axes.axisbelow": True,
        "lines.linewidth": 1.4,
        "mathtext.fontset": "dejavusans",
        "svg.fonttype": "none",
    }
)


class ShapePen(BasePen):
    """Use exact lines and quadratic curves from the RDKit SVG as PDF paths."""

    def __init__(self):
        super().__init__(None)
        self.verts = []
        self.cmd = []

    def _moveTo(self, p):
        self.start = p
        self.verts.append(p)
        self.cmd.append(MPath.MOVETO)

    def _lineTo(self, p):
        self.verts.append(p)
        self.cmd.append(MPath.LINETO)

    def _curveToOne(self, *pts):
        self.verts.extend(pts)
        self.cmd.extend([MPath.CURVE4] * 3)

    def _qCurveToOne(self, *pts):
        self.verts.extend(pts)
        self.cmd.extend([MPath.CURVE3] * 2)

    def _closePath(self):
        self.verts.append(self.start)
        self.cmd.append(MPath.CLOSEPOLY)


W, H = 7.2, 6.6
f = plt.figure(figsize=(W, H), facecolor="white")


def ax(x, y, w, h):
    return f.add_axes([x / W, 1 - (y + h) / H, w / W, h / H])


def text(x, y, s, **kw):
    return f.text(x / W, 1 - y / H, s, va="center", **kw)


def head(x, y, l, title):
    text(x, y, l, fontsize=12, weight="bold")
    text(x + 0.209, y + 0.012, title, fontsize=9.35, weight="bold")


def num(x):
    return f"{x:.2f}".replace("-", "−")


case = json.loads((data / "example.json").read_text(encoding="utf-8"))
singles = {i["site"]: i for i in case["singles"]}
calc = lambda v: round(sum(singles[x]["y"] for x in v["sites"]) - case["y0"], 2)
doubles = case["doubles"]
assert [calc(v) for v in doubles] == [-5.24, -5.36, -5.75] and [t["y"] for t in doubles] == [
    -5.72,
    -5.16,
    -5.90,
]
head(0.025, 0.125, "a", "Three editable sites")
a = ax(0.0, 0.22, 2.55, 2.04)
a.set_xlim(0, 1100)
a.set_ylim(920, 0)
a.set_aspect("equal")
a.axis("off")
positions = {}
for record in json.loads((data / "structure.json").read_text(encoding="utf-8")):
    if len(record) == 5:
        i, x, y, rx, ry = record
        a.add_patch(Ellipse((x, y), 2.3 * rx, 2.45 * ry, fc="#A6E5E8", ec="none"))
        positions[i] = (x, y)
    else:
        label, lw, filled, d = record
        pen = ShapePen()
        parse_path(d, pen)
        p = MPath(pen.verts, pen.cmd)
        a.add_patch(
            PathPatch(
                p,
                facecolor=ink if filled else "none",
                edgecolor=ink if lw else "none",
                lw=lw * 2.04 * 72 / 920,
                joinstyle="miter",
            )
        )
for site, offset in zip([3, 4, 6], [(-106, -16), (-92, 65), (72, 84)]):
    x, y = positions[singles[site]["atom"]]
    a.annotate(
        str(site),
        xy=(x, y),
        xytext=(x + offset[0], y + offset[1]),
        ha="center",
        va="center",
        color="white",
        fontsize=7.6,
        weight="bold",
        bbox=dict(boxstyle="circle,pad=.22", fc=teal, ec="none"),
        arrowprops=dict(arrowstyle="-", color=teal, lw=0.9, shrinkB=6.4),
    )
head(2.55, 0.125, "b", "Two edit paths")
b = ax(2.54, 0.285, 1.93, 1.90)
b.set(xlim=(0, 1), ylim=(0, 1))
b.axis("off")


def node(x, y, item, color, what):
    b.text(
        x,
        y + 0.059,
        str(item["id"]),
        ha="center",
        va="center",
        weight="bold",
        color=color,
        fontsize=8.4,
    )
    b.text(x, y - 0.033, num(item["y"]), ha="center", va="center", color=ink, fontsize=8.2)
    b.text(x, y - 0.131, what, ha="center", va="center", color=muted, fontsize=7.45)


def edge(start, end, site, dx, dy):
    b.add_patch(
        FancyArrowPatch(
            start,
            end,
            arrowstyle="-|>",
            lw=1.12,
            color="#88A4AF",
            mutation_scale=7,
            shrinkA=0,
            shrinkB=0,
        )
    )
    b.text(
        (start[0] + end[0]) / 2 + dx,
        (start[1] + end[1]) / 2 + dy,
        str(site),
        ha="center",
        va="center",
        color="white",
        fontsize=7.45,
        weight="bold",
        bbox=dict(boxstyle="circle,pad=.18", fc=teal, ec="none"),
    )


node(0.5, 0.927, dict(id=case["parent"], y=case["y0"]), ink, "Parent")
node(0.154, 0.547, singles[3], blue, "Single")
node(0.846, 0.547, singles[6], blue, "Single")
node(0.5, 0.17, doubles[1], teal, "Double")
for side, sg in [(-1, 3), (1, 6)]:
    edge((0.5 + side * 0.172, 0.868), (0.5 + side * 0.34, 0.68), sg, -side * 0.012, 0.012)
    edge((0.5 + side * 0.32, 0.35), (0.5 + side * 0.149, 0.167), 9 - sg, -side * 0.015, 0.005)
head(4.61, 0.125, "c", "A reversal at two reads")
c = ax(4.52, 0.31, 2.65, 1.925)
c.set(xlim=(-0.98, 1.68), ylim=(-6.10, -5.025))
c.axis("off")
for j, (v, col, ls, mark) in enumerate(
    zip(doubles, [rust, teal, "#90A6B4"], ["-", "-", "--"], ["s", "o", "D"])
):
    r, y = calc(v), v["y"]
    c.plot([0, 1], [r, y], ls=ls, color=col, lw=1.95 if j < 2 else 1.15, zorder=3 - j)
    c.scatter(
        [0, 1], [r, y], marker=mark, s=27, fc=col if j < 2 else "white", ec=col, lw=1.15, zorder=6
    )
    c.text(
        -0.863,
        r,
        "+".join(str(i) for i in v["sites"]),
        va="center",
        ha="left",
        color=tone[j],
        fontsize=7.95,
    )
    c.text(-0.091, r, num(r), va="center", ha="right", color=tone[j], weight="bold", fontsize=8.1)
    c.text(1.08, y, num(y), va="center", ha="left", color=tone[j], weight="bold", fontsize=8.1)
    c.text(1.08, y - 0.079, str(v["id"]), va="center", ha="left", color=muted, fontsize=7.4)
for x, h in [(-0.725, "Sites"), (-0.03, "Additive"), (1.16, "Recorded")]:
    c.text(x, -5.055, h, ha="center", va="center", fontsize=7.65, weight="bold")
c.text(
    0.09, -6.054, "Permeability (log units)", ha="center", va="center", fontsize=8.15, color=muted
)
# Comparison-level evidence and deviation histogram
s = pd.read_csv(data / "comparisons.csv")
s["delta"] = (s.observed - s.additive).round(2)
assert len(s) == 583 and np.isclose(s.delta.abs().median(), 0.34)
studies = ["Townsend", "Kelly", "Wang", "Le Roux"]
sets = [s[s.source.str.endswith("_" + t)] for t in studies]
assert [len(v) for v in sets] == [439, 140, 3, 1]
cols = ["#279CA1", "#365897", rust, violet]
head(0.025, 2.46, "d", "Double edits across four studies")
head(3.735, 2.46, "e", "Departures from additivity")
d = ax(0.515, 2.997, 2.86, 1.345)
d.set(
    xlim=(-7.65, -3.1),
    ylim=(-7.52, -4.08),
    xticks=[-7, -6, -5, -4],
    yticks=[-7, -6, -5],
    xlabel="Additive score (log units)",
    ylabel="Observed (log units)",
)
d.grid(True, lw=0.56, color=grid)
d.plot([-8, -3], [-8, -3], color=muted, ls=(0, (3, 2.2)), lw=0.85, zorder=1)
for j, (v, col, m) in enumerate(zip(sets, cols, ["o", "^", "s", "D"])):
    d.scatter(
        v.additive,
        v.observed,
        fc=col,
        ec="white",
        lw=0.25,
        marker=m,
        s=[10, 15, 23, 26][j],
        alpha=[0.53, 0.70, 1, 1][j],
        zorder=2 + j,
    )
d.text(-3.27, -7.30, "n = 583", ha="right", va="bottom", color=ink, weight="bold")
e = ax(4.21, 2.997, 2.872, 1.345)
e.set(
    xlim=(-2.61, 2.25),
    ylim=(0, 56),
    xticks=[-2, -1, 0, 1, 2],
    yticks=[0, 10, 20, 30, 40, 50],
    xlabel="Observed − additive (log units)",
    ylabel="Comparisons",
)
e.grid(True, lw=0.56, color=grid, axis="y")
edges = np.arange(-255, 226, 10) / 100
centers = (edges[1:] + edges[:-1]) / 2
base = np.zeros(len(centers))
for v, col in zip(sets, cols):
    h = np.histogram(v.delta, bins=edges)[0]
    e.bar(centers, h, bottom=base, width=0.09, color=col, ec="none")
    base += h
assert base.sum() == 583
e.axvline(0, color=ink, lw=0.8, ls=(0, (2, 2)))
e.text(-2.43, 49, "Median |error|", ha="left", va="center", fontsize=8.1, color=muted)
e.text(-2.43, 41, "0.34", ha="left", va="center", fontsize=10.2, weight="bold")
handles = [
    Line2D(
        [],
        [],
        ls="none",
        marker=m,
        markeredgewidth=0,
        color=col,
        ms=6.3,
        label=t + "  (" + str(len(v)) + ")",
    )
    for v, t, col, m in zip(sets, studies, cols, ["o", "^", "s", "D"])
]
f.legend(
    handles=handles,
    loc="center",
    bbox_to_anchor=(0.506, 1 - 2.75 / H),
    frameon=False,
    ncols=4,
    columnspacing=2.7,
    fontsize=8.25,
    handlelength=1,
    handletextpad=0.32,
)
# Parent-level losses
z = pd.read_csv(data / "parents.csv").sort_values(by=["additive", "id"], ascending=[False, True])
assert len(z) == 23 and z.n.sum() == 70 and sum(z.top_two < z.additive) == 10
head(0.025, 4.985, "f", "Regret for each of 23 parents")
q = ax(1.445, 5.455, 4.76, 0.73)
q.axis("off")
q.set_xlim(-0.5, 22.5)
q.set_ylim(3.5, -0.5)
values = z[["additive", "random_pair", "random_challenger", "top_two"]].to_numpy().T
cmap = LinearSegmentedColormap.from_list(
    "regret", ["#F1F6F8", "#BCE9EA", "#53BCC8", "#087E85", "#153E63"]
)
norm = PowerNorm(gamma=0.5, vmin=0, vmax=0.70)
mesh = q.pcolormesh(
    np.arange(24) - 0.5,
    np.arange(5) - 0.5,
    values,
    cmap=cmap,
    norm=norm,
    edgecolors="white",
    lw=1.12,
)
for j, lab in enumerate(["Additive only", "Random pair", "Leader + random", "Top two"]):
    q.text(-0.89, j, lab, ha="right", va="center", fontsize=8.05, color=ink)
    q.text(
        24.49,
        j,
        f"{values[j].mean():.5f}",
        ha="center",
        va="center",
        weight="bold" if j == 3 else "normal",
        fontsize=8.25,
        color=teal if j == 3 else ink,
    )
ix = np.flatnonzero(z.id.to_numpy() == 5085)[0]
q.text(24.49, -1.006, "Mean", ha="center", va="center", weight="bold", fontsize=8)
for k, row in enumerate(z.itertuples()):
    j = next(j for j, t in enumerate(studies) if row.source.endswith("_" + t))
    q.add_patch(Rectangle((k - 0.474, -1.14), 0.948, 0.396, fc=cols[j], ec="none", clip_on=False))
q.text(-0.89, -0.93, "Study", ha="right", va="center", fontsize=7.95, color=muted)
q.add_patch(Rectangle((ix - 0.456, -0.45), 0.912, 3.9, fc="none", ec=rust, lw=1.0, clip_on=False))
for j, id in enumerate(z.id):
    q.text(
        j,
        3.76,
        str(id),
        rotation=90,
        va="top",
        ha="center",
        fontsize=7.55,
        color=tone[0] if id == 5085 else muted,
        weight="bold" if id == 5085 else "normal",
    )
q.text(-0.89, 4.56, "Parent ID", ha="right", va="center", fontsize=7.95, color=muted)
bar = ax(4.69, 4.946, 1.95, 0.093)
cb = f.colorbar(
    mesh,
    cax=bar,
    orientation="horizontal",
    ticks=[0, 0.05, 0.2, 0.4, 0.7],
    format=lambda x, pos: f"{x:g}",
)
cb.solids.set_rasterized(False)
cb.solids.set_edgecolor("face")
bar.tick_params(labelsize=7.5, pad=1.8)
bar.text(
    -0.066,
    0.56,
    "Log units",
    ha="right",
    va="center",
    transform=bar.transAxes,
    fontsize=8.05,
    color=muted,
)

finish(f, "Fig4", FONT_SCALE)
