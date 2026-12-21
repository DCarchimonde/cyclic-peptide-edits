"""Fig2. Paired comparisons and the allocation of 148 measurements. See Data_Map.csv for source files."""

from _render import get_inputs, finish
import numpy as np
import pandas as pd
import json
from matplotlib import pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle
from matplotlib.colors import LinearSegmentedColormap

INPUTS = get_inputs("Fig2")
ACCENT = "#007E83"
FONT_SCALE = 1.0


base = INPUTS / "initial/Validation"


def read(fn):
    return pd.read_csv(base / fn, float_precision="round_trip")


x = read("checker/audit.csv").set_index(["id", "policy"])
y = read("checker/intervals.csv").query("A=='mean' and B=='whole'").set_index(["id", "metric"])
g = read("figures/x1_groups.csv")
# Match the separate decision replay whenever included in the analysis package.
if (base / "results/group.csv").exists():
    audit = read("results/group.csv").query("id=='Papp'")
    for k in ("initial", "whole", "mean", "two", "fixed", "pair", "hit", "robust"):
        a = audit[audit.policy == k].sort_values("group")
        assert np.array_equal(a.group, g.group) and np.allclose(a.w, 1)
        assert np.array_equal(a.reads, g[k + "_cost"])
        np.testing.assert_allclose(a.regret, g[k + "_regret"], atol=5e-12, rtol=0)

ink = "#14344A"
teal = ACCENT
blue = "#3C6FA3"
red = "#D26940"
grey = "#536E82"
grid = "#DDE8EA"
purple = "#8068A7"
plt.rcParams.update(
    {
        "font.family": "DejaVu Sans",
        "font.size": 8,
        "pdf.fonttype": 42,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.edgecolor": "#AAC0CB",
        "axes.linewidth": 0.55,
        "xtick.labelsize": 7.45,
        "ytick.labelsize": 7.45,
        "xtick.color": grey,
        "ytick.color": grey,
        "xtick.major.size": 2,
        "ytick.major.size": 2,
        "axes.labelcolor": ink,
        "text.color": ink,
        "axes.axisbelow": True,
        "axes.labelpad": 3,
    }
)
f = plt.figure(figsize=(7.2, 6.98))


def hdr(xx, yy, c, t):
    f.text(xx, yy, c, fontsize=12, va="baseline", weight="bold")
    f.text(xx + 0.029, yy, t, va="baseline", fontsize=9.35, weight="bold")


def rule(yy):
    f.add_artist(Line2D([0.008, 0.992], [yy, yy], transform=f.transFigure, color=grid, lw=0.7))


def ztext(xx, yy, s, c=ink, weight="normal", ha="center", fs=7.45):
    f.text(xx, yy, s, fontsize=fs, color=c, fontweight=weight, ha=ha, va="center")


def hlines(ax, yy, r, c):
    lo, mid, hi = r
    ax.hlines(yy, lo, hi, color=c, lw=1.15)
    ax.plot([lo, hi], [yy, yy], "|", ms=4.2, c=c, mew=0.9)
    ax.plot(mid, yy, "o", ms=5.65, mec="white", mew=0.62, c=c)


items = ["Papp", "Efflux", "KSOL", "HLM", "MLM", "BioSOL", "BioHLM", "BioER", "Papp_ET"]
short = ["Papp", "Efflux", "KSOL", "HLM", "MLM", "Solubility", "HLM", "Efflux", "Papp"]
source = ["ExpansionRx", "", "", "", "", "Biogen", "", "", "ExtraTrees"]
pos = np.array([0, 1, 2, 3, 4, 5.22, 6.22, 7.22, 8.58])
top = 0.914
h = 0.217


def yt(j):
    return top - (j + 0.55) / 9.65 * h


hdr(0.007, 0.969, "a", "Mean regret across held-out groups")
hdr(0.564, 0.969, "b", "Exact hits on the same groups")
ztext(0.013, 0.936, "Source / fit", grey, "bold", "left")
ztext(0.148, 0.936, "Endpoint", grey, "bold", "left")
ztext(0.27, 0.936, "n", grey, "bold")
ztext(0.425, 0.936, "Flexible − Whole", grey, "bold")
ztext(0.70, 0.936, "Flexible − Whole", grey, "bold")
ztext(0.921, 0.936, "Hits  F / W", grey, "bold")
a = f.add_axes([0.302, top - h, 0.242, h])
b = f.add_axes([0.574, top - h, 0.257, h])
a.set(
    xlim=(-0.303, 0.106), xticks=[-0.3, -0.2, -0.1, 0, 0.1], xlabel="Regret difference (σ units)"
)
b.set(xlim=(-21, 21), xticks=[-20, -10, 0, 10, 20], xlabel="Hit rate difference (pp)")
for ax in [a, b]:
    ax.set(ylim=(9.1, -0.55), yticks=[])
    ax.spines["left"].set_visible(False)
    ax.axvline(0, c=ink, lw=0.65, ls=":")
    for p in pos:
        ax.axhline(p, c=grid, lw=0.45, zorder=0)
for k, (s, t, src, p) in enumerate(zip(items, short, source, pos)):
    sig = json.loads((base / "inputs" / (s + ".json")).read_text(encoding="utf-8"))["sigma"]
    q = x.loc[(s, "mean")]
    w = x.loc[(s, "whole")]
    c = teal if k == 0 else (blue if k < 5 else (purple if k < 8 else grey))
    if src:
        ztext(0.013, yt(p), src, c, "bold", "left", 7.25)
    ztext(0.148, yt(p), t, c, "bold" if k == 0 else "normal", "left")
    ztext(0.27, yt(p), str(int(q.groups)), ink)
    ztext(0.921, yt(p), f"{q.expected_hits:.0f} / {w.expected_hits:.0f}", c, "bold")
    for ax, field, factor in [(a, "regret", 1 / sig), (b, "hit", 100)]:
        m = y.loc[(s, field + "_difference")]
        assert np.isclose(m.estimate, q.regret - w.regret if ax == a else q.hit_rate - w.hit_rate)
        hlines(ax, p, m[["low", "estimate", "high"]].to_numpy() * factor, c)
for v in [4.61, 7.90]:
    rule(yt(v))
rule(0.631)
hdr(0.007, 0.597, "c", "Papp choices at 148 readings")
hdr(0.558, 0.597, "d", "Readings per Papp scaffold")
rows = ["initial", "whole", "pair", "mean", "two", "fixed", "hit"]
names = [
    "Initial (free)",
    "Whole",
    "Best pair",
    "Flexible",
    "Top two",
    "Fixed penalty",
    "Hit objective",
]
colors = [grey, blue, blue, teal, ink, purple, red]
cax = f.add_axes([0.167, 0.377, 0.218, 0.176])
cax.set(
    xlim=(0.19, 0.69),
    xticks=[0.2, 0.3, 0.4, 0.5, 0.6],
    ylim=(6.52, -0.52),
    yticks=[],
    xlabel="Mean regret (asinh units)",
)
cax.spines["left"].set_visible(False)
cax.grid(axis="x", color=grid, lw=0.48)
ztext(0.014, 0.565, "Plan", grey, "bold", "left")
ztext(0.407, 0.565, "Regret", grey, "bold")
ztext(0.50, 0.565, "Hits", grey, "bold")
for j, (key, name, co) in enumerate(zip(rows, names, colors)):
    row = x.loc[("Papp", key)]
    assert np.isclose(g[key + "_regret"].mean(), row.regret)
    assert (g[key + "_regret"] == 0).sum() == row.expected_hits
    assert g[key + "_cost"].sum() == (0 if j == 0 else 148)
    yy = 0.553 - 0.176 * (j + 0.52) / 7.04
    ztext(0.014, yy, name, co, "bold" if key in ("mean", "hit") else "normal", "left")
    ztext(0.407, yy, f"{row.regret:.3f}", co)
    ztext(0.5, yy, f"{row.expected_hits:.0f}", co, "bold")
    cax.hlines(j, 0.19, 0.69, lw=0.45, color=grid)
    cax.plot(
        row.regret,
        j,
        marker="D" if key == "hit" else "o",
        markersize=5.9,
        c=co,
        mec="white",
        mew=0.5,
    )
assert np.allclose(g.mean_regret, g.robust_regret, atol=1e-10)
d = f.add_axes([0.651, 0.377, 0.329, 0.168])
M = pd.crosstab(g.mean_cost, g.whole_cost).reindex(
    index=[0, 2, 3, 4], columns=[0, 3, 4, 5, 6, 7, 8], fill_value=0
)
assert M.values.sum() == len(g)
cmap = LinearSegmentedColormap.from_list("t", ["#f4f8f9", "#86d2d0", "#0c7177"])
d.set(xlim=(-0.5, 6.5), ylim=(3.5, -0.5))
d.set(
    xticks=range(7),
    xticklabels=M.columns,
    yticks=range(4),
    yticklabels=M.index,
    xlabel="Whole",
    ylabel="Flexible",
)
for s in d.spines.values():
    s.set_visible(False)
for i, j in np.ndindex(M.shape):
    k = M.iloc[i, j]
    d.add_patch(Rectangle((j - 0.5, i - 0.5), 1, 1, fc=cmap(k / M.values.max()), ec="none", lw=0))
    d.text(
        j,
        i,
        str(k),
        ha="center",
        va="center",
        fontsize=8.35,
        color=("white" if k >= 11 else (ink if k else "#9bb1bc")),
        weight="bold" if k else "normal",
    )
for i in range(1, 7):
    d.axvline(i - 0.5, c="white", lw=1.1)
for j in range(1, 4):
    d.axhline(j - 0.5, c="white", lw=1.1)
ztext(0.818, 0.564, "Number of scaffolds", grey, "bold")
rule(0.31)
hdr(0.007, 0.275, "e", "Papp groups with different losses")
hdr(0.516, 0.275, "f", "Papp tolerance curve")
u = g.mean_regret.values
v = g.whole_regret.values
j = np.argsort(u - v)
j = j[u[j] != v[j]]
delta = (u - v)[j]
e = f.add_axes([0.092, 0.072, 0.385, 0.156])
e.grid(axis="y", color=grid, lw=0.5)
e.bar(np.arange(1, len(j) + 1), delta, width=0.86, color=np.where(delta < 0, teal, red), zorder=2)
e.axhline(0, lw=0.65, c=ink)
e.set(
    xlim=(0.25, len(j) + 0.75),
    ylim=(-2.05, 2.05),
    xticks=[1, 5, 10, 15, 20, 22],
    yticks=[-2, -1, 0, 1, 2],
    xlabel="Group, ordered by difference",
    ylabel="Δ regret (asinh units)",
)
ztext(0.087, 0.246, f"{sum(u < v)} improved", teal, "bold", "left")
ztext(0.265, 0.246, f"{sum(u > v)} worse", red, "bold")
ztext(0.479, 0.246, f"{sum(u == v)} tied, omitted", grey, "normal", "right")
a = f.add_axes([0.585, 0.072, 0.395, 0.156])
xx = np.unique(np.r_[u, v, 0])
diff = (u[:, None] <= xx).sum(0) - (v[:, None] <= xx).sum(0)
assert np.isclose(diff[:-1] @ np.diff(xx), sum(v - u))
for sign, co in [(1, teal), (-1, red)]:
    z = np.maximum(sign * diff, 0) * sign
    a.fill_between(xx, 0, z, step="post", color=co, alpha=0.22, lw=0)
    a.step(xx, z, where="post", color=co, lw=1.15)
a.grid(axis="y", color=grid, lw=0.45)
a.axhline(0, c=ink, lw=0.7)
a.set(
    xlim=(-0.10, 3.55),
    ylim=(-4.8, 5.8),
    xticks=[0, 1, 2, 3],
    yticks=[-4, -2, 0, 2, 4],
    xlabel="Allowed regret (asinh units)",
    ylabel="Net groups",
)
a.scatter(0, diff[0], c=red, s=19, ec="white", lw=0.6, zorder=5)
assert diff[0] == -4 and len(g) == 74 and sum(g.mean_cost) == 148
a.annotate(
    f"{-diff[0]} fewer exact hits",
    (0, diff[0]),
    (0.45, -3.62),
    fontsize=7.35,
    arrowprops=dict(arrowstyle="-", lw=0.65, color=ink),
)
ztext(0.598, 0.246, "Flexible ahead", teal, "bold", "left")
ztext(0.97, 0.246, "Whole ahead", red, "bold", "right")

finish(f, "Fig2", FONT_SCALE)
