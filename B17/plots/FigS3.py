"""FigS3. Local guard and prediction bounds. See Data_Map.csv for source files."""

from _render import get_inputs, finish
import csv
import numpy as np
import matplotlib as mpl
from matplotlib import pyplot as plt
from matplotlib.patches import FancyArrowPatch, Circle, Rectangle
from matplotlib.lines import Line2D

INPUTS = get_inputs("FigS3")
ACCENT = "#007E83"
FONT_SCALE = 1.0


base = INPUTS / "initial/data/f5"


def get(file):
    with (base / file).open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f))


rows = get("profiles.csv")
stats = get("budget.csv")
ink = "#14344A"
muted = "#49677B"
teal = ACCENT
sky = "#50B8C8"
blue = "#3C6FA3"
orange = "#DE7149"
violet = "#8068A7"
grid = "#E2EDF0"
navy = "#225875"
paleblue = "#D9EDF2"
mpl.rcParams.update(
    {
        "font.family": "DejaVu Sans",
        "font.size": 8.1,
        "text.color": ink,
        "axes.labelcolor": ink,
        "xtick.color": muted,
        "ytick.color": muted,
        "axes.linewidth": 0.55,
        "axes.edgecolor": "#AFC7D1",
        "axes.spines.top": False,
        "axes.spines.right": False,
        "xtick.major.size": 2,
        "ytick.major.size": 2,
        "xtick.major.width": 0.6,
        "ytick.major.width": 0.6,
        "xtick.major.pad": 2,
        "ytick.major.pad": 2,
        "ytick.labelsize": 7.5,
        "xtick.labelsize": 7.5,
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "mathtext.fontset": "dejavusans",
        "axes.axisbelow": True,
        "savefig.facecolor": "white",
        "figure.facecolor": "white",
        "savefig.bbox": None,
    }
)
W = 518.4
H = 494.0
fig = plt.figure(figsize=(W / 72, H / 72))


def ax(x, y, w, h):
    return fig.add_axes([x / W, 1 - (y + h) / H, w / W, h / H])


def txt(x, y, s, size=8.2, color=ink, weight="normal", align="left", **kw):
    fig.text(
        x / W,
        1 - y / H,
        s,
        va="center",
        ha=align,
        fontsize=size,
        fontweight=weight,
        color=color,
        **kw,
    )


def title(x, y, letter, heading):
    txt(x, y - 0.5, letter, 12, ink, "bold")
    txt(x + 15, y, heading, 9.5, ink, "bold")


def seg(x, y, w, h, fc):
    fig.add_artist(
        Rectangle(
            (x / W, 1 - (y + h) / H),
            w / W,
            h / H,
            transform=fig.transFigure,
            facecolor=fc,
            edgecolor="none",
            clip_on=False,
        )
    )


def key(x, y, c, s, sm=7.6):
    seg(x, y - 3.2, 7, 6.4, c)
    txt(x + 10, y, s, sm)


def sequence(a, y, values, color1, color2):
    # One background, merged runs of foreground cells. No PDF seams inside runs.
    c = np.r_[False, np.asarray(values, dtype=bool), False]
    edges = np.flatnonzero(c[1:] != c[:-1])
    a.add_patch(Rectangle((0, y), len(values), 1, facecolor=color1, edgecolor="none"))
    for p, q in zip(edges[::2], edges[1::2]):
        a.add_patch(Rectangle((p, y), q - p, 1, facecolor=color2, edgecolor="none"))


def hist(rows):
    return sorted(
        rows,
        key=lambda r: (
            -r["mask"].find("x") if "x" in r["mask"] else -8,
            r["mask"].count("x"),
            r["mask"],
            int(r["target"]),
        ),
    )


names = ["davis", "kiba"]
group = {s: hist([r for r in rows if r["src"] == s]) for s in names}
summary = {s: [r for r in stats if r["src"] == s] for s in names}
for s, m, n, keep in [("davis", 379, 261, 46), ("kiba", 117, 87, 87)]:
    r = group[s]
    q = summary[s][2]
    assert int(q["k"]) == 8 and len(r) == m
    v = np.array([float(a["guarded"]) - float(a["fixed"]) for a in r])
    assert abs(v.mean() - float(q["diff"])) < 1.0e-9
    assert sum("x" in a["mask"] for a in r) == int(q["sets_changed"]) == n
    assert [(v < -1.0e-8).sum(), (v > 1.0e-8).sum(), (np.abs(v) <= 1.0e-8).sum()] == [
        int(q[z]) for z in ("gain", "harm", "tie")
    ]
    assert all(float(a["historical"]) > 1.0e-8 and float(a["unseen"]) <= 1.0e-8 for a in r)
    assert sum(float(a["support"]) > 1.0e-8 for a in r) == keep

# a. Two measurements, three alternatives, and a threshold. This is the S30 example.
title(4, 10, "a", "First departure from a fixed list")
s = ax(4, 19, 246, 111)
s.set_xlim(0, 246)
s.set_ylim(111, 0)
s.axis("off")


def label(x, y, st, size=8.2, c=ink, b="normal", ha="left"):
    s.text(x, y, st, ha=ha, va="center", fontsize=size, color=c, fontweight=b)


def node(x, y, st, c, blank=False):
    s.add_patch(Circle((x, y), 8.5, facecolor="white" if blank else c, edgecolor=c, lw=1.15))
    label(x, y, st, 9.1, c if blank else "white", "bold", "center")


def arrow(x, y, u, v, c=muted, style="-"):
    s.add_patch(
        FancyArrowPatch(
            (x, y),
            (u, v),
            shrinkA=0,
            shrinkB=0,
            mutation_scale=7.0,
            arrowstyle="-|>",
            lw=1.15,
            linestyle=style,
            color=c,
        )
    )


label(1, 9.5, "Fixed", 8.4, ink, "bold")
node(61, 9.5, "1", navy)
node(150, 9.5, "2", navy)
arrow(72, 9.5, 139, 9.5)
label(166, 9.5, "Always read 2", 8.1)
s.plot([0, 242], [24, 24], color=grid, lw=0.8)
label(1, 53, "Adaptive", 8.4, ink, "bold")
node(61, 53, "1", navy)
node(150, 38, "2", navy)
node(150, 72, "3", teal)
arrow(72, 52, 139, 38)
arrow(72, 54, 139, 72, teal)
label(103, 34, "$x_1 < 1$", 8.3, muted, "normal", "center")
label(102, 73, "$x_1 \\geq 1$", 8.3, teal, "normal", "center")
label(166, 38, "Stay in list", 8.1)
label(166, 72, "Leave list", 8.2, teal, "bold")
label(1, 92, "Scores in [0, 2]   ·   departure threshold  $c=1$", 8, muted)
label(1, 105, "Largest possible regret gap   $2-c=1$", 8.3, ink, "bold")
# b. For e <= .4, the adversary withdraws mass only from the .6 atom.
title(259, 10, "b", "Shift in the two-read example")
h = ax(294, 29, 216, 78)
h.set(
    xlim=(0, 0.4),
    ylim=(-0.65, 0.65),
    xticks=[0, 0.1, 0.2, 0.3, 0.4],
    yticks=[-0.6, -0.3, 0, 0.3, 0.6],
    ylabel="Upper bound on Δ regret",
)
h.set_xticklabels(["0", "0.1", "0.2", "0.3", "0.4"])
h.axhline(0, color=muted, lw=0.7)
h.grid(axis="y", lw=0.5, color=grid)
h.axvline(0.2, color="#8BA5B0", ls=(0, (2, 2)), lw=0.7)
e = np.linspace(0, 0.4, 41)
h.fill_between(e, -0.6 + e, -0.6 + 2 * e, color="#E4F3F4")
for slope, c, ls, marker in [(1, blue, "-", "o"), (2, teal, "-", "s"), (3, violet, "--", "D")]:
    h.plot(e, -0.6 + slope * e, color=c, ls=ls, lw=1.55)
    h.plot([0.2], [-0.6 + slope * 0.2], marker=marker, color=c, mec="white", mew=0.6, ms=4.8)
for y, co, lab, dash in [
    (35, violet, "Crude box", "--"),
    (46, teal, "Sharp box", "-"),
    (57, blue, "Historical only", "-"),
]:
    fig.add_artist(
        Line2D(
            [299 / W, 313 / W],
            [1 - y / H] * 2,
            color=co,
            lw=1.5,
            ls=dash,
            transform=fig.transFigure,
        )
    )
    txt(317, y, lab, 7.6, co, "bold")
txt(402, 129, "Total variation radius", 8.1, ink, "normal", "center")
# c,d. Each column is a target. A filled teal cell marks a read outside its static set.
title(4, 149, "c", "Davis   ·   379 targets   ·   p$K_d$")
title(306, 149, "d", "KIBA   ·   117 targets   ·   score")
key(6, 165, paleblue, "Inside fixed list")
key(96, 165, teal, "Outside list")
key(174, 165, blue, "Lower regret")
key(251, 165, orange, "Higher regret")
key(335, 165, violet, "Positive margin at TV = 0.10")
for j, (src, x, w) in enumerate([("davis", 36, 256), ("kiba", 338, 172)]):
    records = group[src]
    n = len(records)
    q = summary[src][2]
    K = int(q["sets_changed"])
    tie = int(q["tie"])
    gain = int(q["gain"])
    harm = int(q["harm"])
    m = np.array([[int(v == "x") for v in r["mask"]] for r in records]).T
    v = np.array([float(r["guarded"]) - float(r["fixed"]) for r in records])
    support = np.array([float(r["support"]) > 1.0e-8 for r in records])
    h = ax(x, 185, w, 56)
    for rid, step in enumerate(m):
        sequence(h, rid, step, paleblue, teal)
    h.set_ylim(8, 0)
    h.set_xlim(0, n)
    h.set_yticks(np.arange(0.5, 8, 1), np.arange(1, 9), fontsize=7)
    h.set_ylabel("Read", labelpad=2)
    h.set_xticks([])
    h.tick_params(axis="y", length=0)
    for u in h.spines.values():
        u.set_visible(False)
    for k in range(1, 8):
        h.axhline(k, color="white", lw=0.52)
    h.axvline(n - K, color=ink, lw=0.75)
    txt(x + w * (1 - K / n) / 2, 177.5, str(n - K) + " same", 7.4, muted, "bold", "center")
    txt(x + w * (1 - 0.5 * K / n), 177.5, str(K) + " changed sets", 7.6, teal, "bold", "center")
    h = ax(x, 247, w, 52)
    h.axvspan(0, n - K, color="#F0F5F7")
    h.axhline(0, color="#7995A3", lw=0.55)
    h.set_xlim(0, n)
    h.grid(axis="y", lw=0.5, color=grid)
    h.axvline(n - K, color=ink, lw=0.6)
    h.set_ylim(*[(-2.5, 2.5), (-1.3, 1.3)][j])
    h.set_yticks([[-2, 0, 2], [-1, 0, 1]][j])
    h.set_ylabel("Δ regret", labelpad=1.2)
    h.set_xticks([])
    h.spines["bottom"].set_visible(False)
    for condition, c in [(v < -1.0e-8, blue), (v > 1.0e-8, orange)]:
        centers = np.arange(n)[condition] + 0.5
        h.vlines(centers, 0, v[condition], lw=[0.92, 1.5][j], colors=c)
        h.scatter(
            centers, v[condition], s=[5.4, 8][j], c=c, edgecolors="white", linewidths=0.2, zorder=3
        )
    h = ax(x, 303, w, 7.4)
    sequence(h, 0, support, grid, violet)
    h.set_xlim(0, n)
    h.set_ylim(0, 1)
    h.axis("off")
    txt(x - 5, 306.7, str(support.sum()), 7.6, violet, "bold", "right")
    txt(
        x + w * 0.5,
        320,
        f"{gain} lower    ·    {tie} tied    ·    {harm} higher",
        8.1,
        ink,
        "bold",
        "center",
    )
# e. Distinct scales. Paired block-resampling ranges with frozen policies.
title(4, 341, "e", "Mean change by measurement budget")
for j, (src, x, w, lo, hi, unit, lab) in enumerate(
    [
        ("davis", 43, 94, -0.081, 0.039, "p$K_d$", "Davis"),
        ("kiba", 179, 107, -0.083, 0.083, "score", "KIBA"),
    ]
):
    txt(x + w * 0.5, 358, lab + "  ·  " + unit, 8.1, ink, "bold", "center")
    a = ax(x, 369, w, 91)
    v = summary[src]
    assert [int(r["k"]) for r in v] == [2, 4, 8, 16]
    a.set(
        xlim=(-0.37, 3.37),
        ylim=(lo, hi),
        xticks=[0, 1, 2, 3],
        yticks=[[-0.06, -0.03, 0, 0.03], [-0.08, -0.04, 0, 0.04, 0.08]][j],
    )
    a.set_xticklabels([2, 4, 8, 16])
    a.grid(axis="y", color=grid, lw=0.5)
    a.axhline(0, color=muted, lw=0.7)
    a.axvspan(1.65, 2.35, color="#DFEFEE", zorder=0)
    for i, r in enumerate(v):
        c = teal if i == 2 else muted
        d, l, u = [float(r[k]) for k in ("diff", "lo", "hi")]
        a.errorbar(
            [i],
            [d],
            yerr=[[d - l], [u - d]],
            fmt="o",
            color=c,
            mew=0.95,
            ms=4.6 if i == 2 else 3.8,
            lw=1.15,
            capsize=2.2,
        )
    a.get_xticklabels()[2].set_fontweight("bold")
    a.get_xticklabels()[2].set_color(teal)
    if not j:
        a.set_ylabel("Δ regret", labelpad=1.5)
    txt(x + w / 2, 483, "Reads per target", 8.1, ink, "normal", "center")
# f. Empirical exceedance curve. Percent convention applies to both axes.
title(305, 341, "f", "Protection against unseen profiles")
x = 351
w = 158
a = ax(x, 369, w, 91)
a.set(ylim=(0, 101), xlim=(0, 1.82), xticks=[0, 0.5, 1, 1.5], yticks=[0, 25, 50, 75, 100])
a.set_xticklabels(["0", "0.5", "1.0", "1.5"])
a.grid(axis="y", color=grid, lw=0.5)
a.set_ylabel("Positive margin (%)", labelpad=1)
a.axhline(50, color=muted, lw=0.65, ls=(0, (3, 2)))
for j, (src, col, lab, ls) in enumerate(
    [("davis", teal, "Davis", "-"), ("kiba", violet, "KIBA", "--")]
):
    r = np.sort([float(t["radius"]) * 100 for t in group[src]])
    xx = np.r_[0, r, 1.82]
    yy = np.r_[1, 1.0 - np.arange(1, len(r) + 1) / len(r), 0] * 100
    a.step(xx, yy, where="post", color=col, ls=ls, lw=1.35)
    a.scatter([np.median(r)], [50], color=col, edgecolor="white", lw=0.6, s=21, zorder=5)
    a.vlines(np.median(r), 0, 50, ls=":", color=col, lw=0.8)
    xpos = [352, 432][j]
    fig.add_artist(
        Line2D(
            [xpos / W, (xpos + 12) / W],
            [1 - 358 / H] * 2,
            color=col,
            lw=1.7,
            ls=ls,
            transform=fig.transFigure,
        )
    )
    txt(xpos + 15, 358, lab, 8.0, col, "bold")
    a.annotate(
        f"{np.median(r):.3f}%",
        xy=(np.median(r), 50),
        xytext=[(1.19, 74), (0.15, 25)][j],
        va="center",
        fontsize=7.6,
        color=col,
        fontweight="bold",
        arrowprops=dict(arrowstyle="-", color=col, shrinkA=1.2, shrinkB=3.5, lw=0.58),
    )
txt(x + w / 2, 483, "Total variation radius (%)", 8.1, ink, "normal", "center")

finish(fig, "FigS3", FONT_SCALE)
