"""FigS7. Budget reallocation across groups. See Data_Map.csv for source files."""

from _render import get_inputs, finish
import csv
import json
from fractions import Fraction
import numpy as np
import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, Circle, FancyBboxPatch
from matplotlib.ticker import FormatStrFormatter
from matplotlib.colors import to_rgb

INPUTS = get_inputs("FigS7")
ACCENT = "#007E83"
FONT_SCALE = 1.0


src = INPUTS / "initial/data/f3"


ink = "#14344A"
teal = ACCENT
cyan = "#50B8C8"
blue = "#3C6FA3"
orange = "#DE7149"
violet = "#8068A7"
grid = "#E2EDF0"
gray = "#446677"
paper = "#FFFFFF"
warm = "#B24922"
lt = "#B3C7D1"
muted = "#CDDCE3"
tasks = ["site", "logp", "tb", "tm", "ri", "syr"]
names = ["Sites", "Formula", "Boiling", "Melting", "Index", "Syrres"]
colors = ["#3D80A8", "#48B5BD", "#8482B6", "#E78A61", "#358C84", "#C89A49"]


def load(name):
    with (src / name).open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f))


groups = load("groups.csv")
assert len(groups) == len({(q["task"], q["group"]) for q in groups}) == 3528
totals = {k["task"]: k for k in load("summary.csv")}
checks = json.loads((src / "checks.json").read_text(encoding="utf-8"))
assert [Fraction(checks[q]) for q in ["nominal_loss_forest", "nominal_loss_pairs"]] == [
    Fraction(5, 64),
    Fraction(3, 64),
]
left = np.zeros((2, 6), int)
right = np.zeros((6, 6), int)
counts = np.zeros((6, 3), int)
rates = np.zeros((6, 2), float)
observed = np.zeros((6, 2), float)
for j, t in enumerate(tasks):
    tab = totals[t]
    a = np.array(
        [
            [
                float(r[k])
                for k in [
                    "int_reads",
                    "for_reads",
                    "int_loss",
                    "for_loss",
                    "int_bound",
                    "for_bound",
                ]
            ]
            for r in groups
            if r["task"] == t
        ]
    )
    i, f, y0, y1, h0, h1 = a.T
    delta = f - i
    dn, up = delta < 0, delta > 0
    assert i.sum() == f.sum() == 2 * len(a) and np.all(f[dn] == 0)
    assert np.all((delta != 0) | ((y1 == y0) & (h1 == h0)))
    left[:, j] = [2 * (delta == -2).sum(), 3 * (delta == -3).sum()]
    for q, (l, h) in enumerate([(1, 1), (2, 2), (3, 4), (5, 8), (9, 20)]):
        right[j, q] = delta[(i > 0) & (delta >= l) & (delta <= h)].sum()
    right[j, 5] = delta[(i == 0) & up].sum()
    assert right[j].sum() == left[:, j].sum() == int(tab["moved"]) and right[j, -1] == int(
        tab["to_new"]
    )
    n = dn.sum() + up.sum()
    assert n == sum(int(tab[k]) for k in ("expanded", "newly_opened", "dropped"))
    counts[j] = [(y1 < y0).sum(), ((y1 == y0) & (dn | up)).sum(), (y1 > y0).sum()]
    assert counts[j].sum() == n
    for l, (change, label) in enumerate(
        [(y1 - y0, "recovered_fraction"), (h1 - h0, "adverse_fraction")]
    ):
        rates[j, l] = -change[up].sum() / change[dn].sum()
        assert np.isclose(rates[j, l], float(tab[label]), rtol=1.0e-8)
    observed[j] = [(y1 - y0)[dn].sum(), (y0 - y1)[up].sum()]
assert left.sum() == 2680 and right[:, :-1].sum() == 2620 and counts.sum() == 2060
print(
    "Group counts with lower, tied, higher regret after a change",
    counts.tolist(),
    counts.sum(axis=0).tolist(),
)
print("Donor reads", left.sum(axis=1), "recipient reads", right.sum(axis=0))
mpl.rcParams.update(
    {
        "font.family": "DejaVu Sans",
        "mathtext.fontset": "dejavusans",
        "font.size": 8,
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "savefig.facecolor": "white",
        "text.color": ink,
        "axes.labelcolor": ink,
        "xtick.color": gray,
        "ytick.color": gray,
        "axes.edgecolor": lt,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.linewidth": 0.65,
        "xtick.major.size": 2.5,
        "ytick.major.size": 2.5,
        "xtick.major.width": 0.6,
        "ytick.major.width": 0.6,
        "axes.axisbelow": True,
        "xtick.labelsize": 7.4,
        "ytick.labelsize": 7.4,
    }
)
W = 518.4
H = 483
fig = plt.figure(figsize=(W / 72, H / 72))


def axis(x, y, w, h):
    return fig.add_axes([x / W, 1 - (y + h) / H, w / W, h / H])


def canvas(x, y, w, h):
    a = axis(x, y, w, h)
    a.set_xlim(0, w)
    a.set_ylim(h, 0)
    a.axis("off")
    return a


def title(x, y, key, label):
    fig.text(x / W, 1 - y / H, key, fontsize=12.3, weight="bold", ha="left", va="baseline")
    fig.text((x + 15) / W, 1 - y / H, label, fontsize=9.2, weight="bold", ha="left", va="baseline")


def txt(a, x, y, s, size=8, color=ink, align="left", bold=False, **kwargs):
    return a.text(
        x,
        y,
        s,
        ha=align,
        va="center",
        fontsize=size,
        color=color,
        weight="bold" if bold else "normal",
        **kwargs,
    )


def square(a, x, y, w, h, col, **kw):
    a.add_patch(Rectangle((x, y), w, h, facecolor=col, edgecolor="none", **kw))


def line(a, x0, y0, x1, y1, c=grid, lw=0.7, **kw):
    a.plot([x0, x1], [y0, y1], lw=lw, c=c, solid_capstyle="butt", **kw)


def faint(c, frac):
    return tuple((1 - frac) + frac * v for v in to_rgb(c))


def mark(ax, x, y, shape, c, rad):
    ax.plot(
        x,
        y,
        marker=shape,
        ms=rad,
        markerfacecolor=c,
        markeredgecolor="white",
        markeredgewidth=0.6,
        ls="none",
        zorder=4,
        clip_on=False,
    )


# A. The two unit-cost schedules up to a permutation of the three groups.
title(2, 12, "a", "Six reads in three groups")
a = canvas(2, 18, 159, 125)
for u, (cnt, descr, col) in enumerate(
    [((3, 3, 0), "Two triples", orange), ((2, 2, 2), "Three pairs", teal)]
):
    center = 46 + u * 75
    txt(a, center, 9, descr, 8.05, warm if u == 0 else col, "center", True)
    for v, size in enumerate(cnt):
        y = 30 + v * 24
        if u == 0:
            txt(a, 2, y, str(v + 1), 7.6, gray)
        square(a, center - 30, y - 10, 60, 20, faint(col, 0.075) if size else "#F0F4F7")
        for z in range(3):
            x = center + (z - 1) * 17.8
            opts = {"fc": col if z < size else paper, "ec": col if z < size else lt, "lw": 0.92}
            a.add_patch(
                Circle((x, y), 5.8, **opts)
                if u
                else FancyBboxPatch(
                    (x - 5.3, y - 5.3),
                    10.6,
                    10.6,
                    boxstyle="round,pad=0,rounding_size=1.2",
                    **opts,
                )
            )
            if z == 0:
                a.add_patch(Circle((x, y), 2.1, facecolor=paper if size else ink, ec="none"))
for xx, hue, ss in [(20, ink, "Measured"), (90, paper, "Untested")]:
    a.add_patch(Circle((xx, 101), 4.3, fc=hue, ec=lt if hue == paper else ink, lw=0.92))
    txt(a, xx + 9, 101, ss, 7.65, gray)
a.add_patch(Circle((20, 115), 4.3, fc=ink, ec=ink, lw=0.92))
a.add_patch(Circle((20, 115), 1.8, fc=paper, ec="none"))
txt(a, 29, 115, "Dot marks initial choice", 7.65, gray)
# B and C share the colors and marker shapes with the two layouts above.
title(169, 12, "b", "Independent outcomes")
a = axis(200, 26, 141, 91)
p = np.linspace(0, 1, 501)
b = p * (1 - p)
u = b * (2 - p) / 3
v = b * (1 - p)
a.fill_between(p, u, v, where=p <= 0.5, color=faint(orange, 0.20))
a.fill_between(p, u, v, where=p >= 0.5, color=faint(teal, 0.17))
a.grid(axis="y", color=grid, lw=0.65)
a.axvline(0.5, c=gray, lw=0.75, ls=(0, (2, 2)))
a.axvline(0.75, c=lt, lw=0.7, ls=(0, (2, 2)))
for y, c, style in [(u, orange, "s"), (v, teal, "o")]:
    a.plot(p, y, lw=1.8, c=c)
    mark(a, 0.75, y[375], style, c, 6.2)
a.set(xlim=(0, 1), ylim=(0, 0.16), yticks=[0, 0.05, 0.10, 0.15], xticks=[0, 0.25, 0.5, 0.75, 1])
a.yaxis.set_major_formatter(FormatStrFormatter("%.2f"))
a.set_xticklabels(["0", ".25", ".50", ".75", "1"])
a.set_ylabel("Mean regret", fontsize=7.9, labelpad=1)
a.set_xlabel("Success probability, $p$", labelpad=1.8)
# Slopes cross when the evaluation law changes at p = .75.
title(356, 12, "c", "Two criteria at $p=0.75$")
a = axis(391, 26, 92, 91)
a.set(xlim=(-0.2, 1.20), ylim=(0, 13.5), yticks=[], xticks=[0, 1])
a.set_xticklabels(["Worst case", "Independent"])
a.set_xlabel("Mean regret", labelpad=2.1)
a.spines["left"].set_visible(False)
for x in (0, 1):
    line(a, x, 0, x, 13.5, lt, 0.9, ls=(0, (2, 2)))
a.grid(axis="y", color=grid, lw=0.65)


def scaled(p):
    b = p * (1 - p)
    return ((2 * b / 3, b * (2 - p) / 3), (b, b * (1 - p)))


plans = scaled(Fraction(3, 4))
vals0, vals1 = [tuple(int(v * 64) for v in w) for w in plans]
assert (vals0, vals1) == ((8, 5), (12, 3))
for vals, c, shape, dk in [(vals0, orange, "s", warm), (vals1, teal, "o", teal)]:
    a.plot([0, 1], vals, color=c, lw=1.9)
    for idx, val in enumerate(vals):
        mark(a, idx, val, shape, c, 7.1)
        txt(
            a,
            idx + (0.098 if idx else -0.098),
            val,
            str(val) + "/64",
            8.4,
            dk,
            "left" if idx else "right",
            True,
            clip_on=False,
        )
a.spines["bottom"].set_visible(True)
a.tick_params(axis="x", length=0, pad=4)
# D. Balance sheet for the 2,680 moved reads. The two breakdowns are
# marginal counts. There is no claim of matched donor-recipient pairs.
mv = left.sum(axis=0)
assert np.array_equal(mv, right.sum(axis=1))
assert np.array_equal(left.sum(axis=1), [2 * 725, 3 * 410])
assert np.array_equal(right.sum(axis=0), [324, 466, 716, 631, 483, 60])
title(2, 162, "d", f"How the forest design moved {mv.sum():,} reads")
a = canvas(2, 168, 514, 145)
# Use a common saturation scale across the two sets of within-task shares.
cold = "#406FA1"
sea = "#007F83"


def tint(c, p):
    return faint(c, 0.05 + 0.95 * p)


txt(a, 292, -9, "Share of reads moved within a task", 7.35, gray)
txt(a, 438, -9, "0", 7.2, gray, "right")
for k in range(20):
    for v, col in enumerate([cold, sea]):
        square(a, 442 + 2.2 * k, -13 + v * 4.4, 2.25, 4.1, tint(col, k / 19), clip_on=False)
txt(a, 490, -9, "100%", 7.2, gray)
# Numeric values are read counts. The signs in the headers denote a
# per-group change in the number of reads, not a signed cell value.
don = [185, 225]
rec = [274 + 42 * k for k in range(5)] + [493]
for x0, x1, label, c in [
    (2, 150, "Reads moved", gray),
    (165, 245, "Dropped groups", cold),
    (254, 462, "Expanded groups", sea),
    (473, 512, "New", sea),
]:
    txt(a, (x0 + x1) / 2, 5, label, 7.85, c, "center", True)
    line(a, x0, 12, x1, 12, faint(c, 0.66), 0.78)
txt(a, 2, 20, "Task", 7.5, gray)
txt(a, 149, 20, "Total", 7.5, gray, "right")
for xx, name in zip(don + rec, ["−2", "−3", "+1", "+2", "+3–4", "+5–8", "+9–20", "All"]):
    txt(a, xx, 20, name, 7.55, gray, "center")
for j, t in enumerate(tasks):
    y = 34 + j * 15.8
    square(a, 2, y - 4, 3.7, 8, colors[j])
    txt(a, 10, y, names[j], 7.85)
    square(a, 54, y - 3.3, 62, 6.6, "#EEF3F6")
    square(a, 54, y - 3.3, 62 * mv[j] / max(mv), 6.6, "#64899C")
    txt(a, 149, y, f"{mv[j]:,}", 7.85, ink, "right", True)
    for x, v, c in [(xx, n, cold) for xx, n in zip(don, left[:, j])] + [
        (xx, n, sea) for xx, n in zip(rec, right[j])
    ]:
        p = v / mv[j]
        square(a, x - 19.45, y - 7.15, 38.90, 14.3, tint(c, p))
        txt(a, x, y, f"{v:,}", 7.9, paper if p > 0.68 else ink if v else gray, "center", p > 0.68)
line(a, 2, 124, 512, 124, lt, 0.75)
txt(a, 2, 134, "All tasks", 7.9, ink, "left", True)
txt(a, 149, 134, f"{mv.sum():,}", 8.1, ink, "right", True)
for x, v in zip(don + rec, [*left.sum(axis=1), *right.sum(axis=0)]):
    txt(a, x, 134, f"{v:,}", 8, cold if x in don else sea, "center", True)
# E. Outcomes in all changed groups. F. Net regret recovered per unit lost.
title(2, 331, "e", "Decisions after reallocation")
title(284, 331, "f", "Value recovered per unit lost")
a = canvas(2, 337, 276, 145)
txt(a, 75, 7, "Groups", 7.6, gray, "right")
for xx, c, k in [(87, teal, "Lower"), (139, muted, "Tied"), (184, orange, "Higher regret")]:
    square(a, xx, 3.8, 6.5, 6.5, c)
    txt(a, xx + 9, 7, k, 7.5)
w = 173
for j in range(6):
    n = sum(counts[j])
    y = 25 + j * 18
    square(a, 2, y - 4, 3.7, 8, colors[j])
    txt(a, 10, y, names[j], 7.8)
    txt(a, 75, y, f"{n:,}", 7.65, gray, "right")
    st = 87
    for m, c in zip(counts[j], [teal, muted, orange]):
        ht = w * m / n
        square(a, st, y - 6.3, ht - 0.4, 12.6, c)
        if ht > 14:
            txt(a, st + ht / 2, y, str(m), 7.1, ink if c != teal else paper, "center")
        st += ht
line(a, 87, 126, 87 + w, 126, lt, 0.62)
for q in range(5):
    x = 87 + q * w / 4
    line(a, x, 126, x, 128.5, lt, 0.62)
    txt(a, x, 135, f"{25 * q}%", 7.35, gray, "center")
a = canvas(284, 337, 232, 145)
for x, c, shape, desc in [(15, blue, "o", "Observed"), (102, violet, "D", "Adverse distribution")]:
    mark(a, x, 7, shape, c, 6.7)
    txt(a, x + 7, 7, desc, 7.5)
fx = lambda v: 16 + 106 * v
for z in [0, 0.5, 1.0, 1.5, 2.0]:
    x = fx(z)
    line(
        a,
        x,
        15,
        x,
        126,
        gray if z == 1 else grid,
        0.85 if z == 1 else 0.65,
        ls=(0, (2, 2)) if z == 1 else "-",
    )
    line(a, x, 126, x, 128.5, lt, 0.62)
    txt(a, x, 135, f"{z:g}", 7.35, gray, "center")
line(a, fx(0), 126, fx(2), 126, lt, 0.62)
for j, (u, v) in enumerate(rates):
    y = 25 + j * 18
    line(a, fx(u), y, fx(v), y, lt, 1.6)
    for value, shape, c, sgn in [(u, "o", blue, -1), (v, "D", violet, 1)]:
        x = fx(value)
        mark(a, x, y, shape, c, 6.6)
        txt(
            a,
            x + sgn * 6,
            y,
            f"{value:.3f}",
            7.5,
            c,
            "left" if sgn > 0 else "right",
            True,
            bbox=dict(facecolor=paper, edgecolor="none", pad=0.35),
        )

finish(fig, "FigS7", FONT_SCALE)
