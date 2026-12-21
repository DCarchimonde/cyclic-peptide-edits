"""FigS5. Partial measurements across tasks. See Data_Map.csv for source files."""

from _render import get_inputs, finish
import csv
from collections import Counter
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, PathPatch
from matplotlib.path import Path as DrawPath
import numpy as np

INPUTS = get_inputs("FigS5")
ACCENT = "#007E83"
FONT_SCALE = 1.0


data = INPUTS / "initial/data/f2"


def rows(name):
    with (data / (name + ".csv")).open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f))


S = rows("results")
G = rows("groups")
C = rows("contrasts")
T = rows("transfer")
for g in G:
    g["paid"] = set(map(int, g["ranks"].split("|"))) if g["ranks"] else set()
    for name in ("reads", "group", "size"):
        g[name] = int(g[name])
    for name in ("prior", "two", "mix0", "whole"):
        g[name] = float(g[name])
    assert len(g["paid"]) == g["reads"] and max(g["paid"], default=0) <= g["size"]
for row in S:
    v = [g for g in G if g["task"] == row["task"]]
    assert len(v) == int(row["n"]) and sum(g["reads"] for g in v) == 2 * len(v)
    gain = sum(g["prior"] - g["mix0"] for g in v)
    p = sum(g["prior"] - g["mix0"] for g in v if 0 < g["reads"] < g["size"])
    assert abs(p / gain - float(row["share"])) < 1.0e-8
    for z in [c for c in C if c["task"] == row["task"]]:
        diffs = np.array([g["mix0"] - g[z["against"]] for g in v])
        assert abs(float(z["delta"]) - diffs.mean()) < 1.0e-8
        assert int(z["wins"]) == sum(diffs < -1e-10) and int(z["losses"]) == sum(diffs > 1e-10)
        sampled = np.random.default_rng(187).integers(0, len(v), size=(10000, len(v)))
        limits = np.quantile(diffs[sampled].mean(axis=1), [0.025, 0.975])
        np.testing.assert_allclose(limits, [float(z["lo"]), float(z["hi"])], atol=1.0e-8, rtol=0)
    t = next(t for t in T if t["task"] == row["task"])
    for g in v:
        h = g["paid"]
        category = (
            "skip" if not h else "same" if h == {1, 2} else "added" if {1, 2} < h else "other"
        )
        assert category == g["change"] and g["label"] == "G" + str(g["group"] + 1)
    for key in ("skip", "added", "other"):
        values = np.array([g["mix0"] - g["two"] for g in v if g["change"] == key])
        assert abs(float(t[key + "_sum"]) - values.sum()) < 1.0e-8
        assert abs(float(t[key + "_contribution"]) - values.sum() / len(v)) < 1.0e-8
        assert int(t[key + "_wins"]) == sum(values < -1.0e-10)
        assert int(t[key + "_losses"]) == sum(values > 1.0e-10)
assert len(G) == 261 and sum(g["size"] for g in G) == 1168
assert [
    sum(int(t[key]) for t in T)
    for key in [
        "skipped",
        "same_pair",
        "superset",
        "non_nested",
        "extra_reads",
        "replaced_reads",
        "added_wins",
        "skip_losses",
    ]
] == [58, 91, 109, 3, 116, 3, 27, 23]
ink = "#14344A"
teal = ACCENT
cyan = "#50B8C8"
blue = "#3C6FA3"
rust = "#DE7149"
violet = "#8068A7"
grid = "#E2EDF0"
sub = "#425F72"
flat = "#DFE9ED"
grey = "#8DA5B4"
gold = "#DCA746"
plt.rcParams.update(
    {"font.family": "DejaVu Sans", "font.size": 8, "pdf.fonttype": 42, "ps.fonttype": 42}
)
W = 518.4
H = 496
fig = plt.figure(figsize=(W / 72, H / 72), facecolor="white")
ax = fig.add_axes((0, 0, 1, 1), xlim=(0, W), ylim=(H, 0))
ax.set_axis_off()


def label(x, y, s, sz=8, colour=ink, weight="normal", align="left", **kwargs):
    return ax.text(
        x, y, s, ha=align, va="center", fontsize=sz, color=colour, fontweight=weight, **kwargs
    )


def box(x, y, w, h, c, **kw):
    ax.add_patch(Rectangle((x, y), w, h, fc=c, ec="none", lw=0, **kw))


def line(x, y, x2, y2, c=grid, lw=0.65, ls="-"):
    ax.plot([x, x2], [y, y2], color=c, lw=lw, ls=ls, solid_capstyle="butt", zorder=0.5)


def title(x, y, k, s):
    label(x, y, k, 12, ink, "bold")
    label(x + 15, y + 0.2, s, 9.3, ink, "bold")


def key(x, y, s, c):
    box(x, y - 3.4, 7, 6.8, c)
    label(x + 10, y, s, 7.7, sub)


def signed(a, nd=2):
    return f"{a:+.{nd}f}".replace("-", "−")


def marker(x, y, c, kind):
    ax.plot(x, y, marker=kind, ms=5.4, mec="white", mew=0.58, ls="", mfc=c, zorder=3)


# Candidate ranks and three paired outcomes in exactly the same column order.
title(1, 8, "a", "Flexible allocation across 261 scaffold groups")
label(516, 8, "522 reads across 1,168 candidate slots", 8, sub, align="right")
key(61, 24, "Partial list", blue)
key(133, 24, "Full list", violet)
key(190, 24, "Unread", flat)
key(264, 24, "Lower regret", teal)
key(342, 24, "Higher regret", rust)
key(424, 24, "Tie", flat)
abbrev = ["BACE-1", "Caco-2", "PPBR", "Micro.", "Hep."]
full = ["BACE-1", "Caco-2", "PPBR", "Microsomes", "Hepatocytes"]
left = 60
right = 516
gap = 5
step = (right - left - 4 * gap) / len(G)
x = left
ry = 47
rh = 6.7
for j, (s, short) in enumerate(zip(S, abbrev)):
    arr = sorted(
        [g for g in G if g["task"] == s["task"]], key=lambda r: (r["reads"], r["size"], r["group"])
    )
    width = len(arr) * step
    label(x + 0.5 * width, 38, short + "  " + s["n"], 7.8, ink, "bold", "center")
    for g in arr:
        for rank in range(1, g["size"] + 1):
            col = (violet if g["reads"] == g["size"] else blue) if rank in g["paid"] else flat
            box(x, ry + (rank - 1) * rh, step - 0.10, rh - 0.52, col)
        masked = g["prior"] if 0 < g["reads"] < g["size"] else g["mix0"]
        for k, v in enumerate([masked, g["whole"], g["two"]]):
            a = g["mix0"] - v
            box(
                x,
                105 + 11 * k,
                step - 0.06,
                8,
                teal if a < -1e-10 else rust if a > 1e-10 else flat,
            )
        x += step
    x += gap
    if j < 4:
        line(x - gap / 2, 34, x - gap / 2, 135, grid)
for i in [1, 3, 5, 8]:
    label(left - 5, ry + (i - 0.5) * rh, str(i), 7.3, sub, align="right")
label(1, 65, "Predicted", 7.7, sub)
label(1, 75, "rank", 7.7, sub)
for i, t in enumerate(["vs masked", "vs Whole", "vs Top two"]):
    label(54, 109 + 11 * i, t, 7.6, sub, align="right")
line(1, 145, 516, 145)
# Below, x in panel b is relative to all observed gain. Panel c uses original regret.
title(1, 158, "b", "Gain on the same list")
title(230, 158, "c", "Regret after changing lists")
key(63, 177, "Partial", blue)
key(120, 177, "Full", violet)
marker(251, 177, teal, "o")
label(259, 177, "vs Whole", 7.8, sub)
marker(318, 177, ink, "D")
label(326, 177, "vs Top two", 7.8, sub)
label(514, 177, "Wins / losses", 7.8, sub, align="right")
x0 = 64
x1 = 180
f0 = 236
f1 = 451
px = lambda x: f0 + (x + 65) / 110 * (f1 - f0)
for k in (0, 25, 50, 75, 100):
    p = x0 + (x1 - x0) * k / 100
    line(p, 187, p, 294)
    label(p, 303, str(k), 7.5, sub, align="center")
for k in (-60, -40, -20, 0, 20, 40):
    p = px(k)
    line(p, 187, p, 294, grid if k else sub, 0.7 if k else 0.9, "-" if k else "--")
    label(p, 303, str(k).replace("-", "−"), 7.5, sub, align="center")
for i, (name, s) in enumerate(zip(full, S)):
    y = 197 + i * 21.5
    if i == 3:
        box(0, y - 10.25, 517, 20.5, "#F1F7F8", zorder=-1)
    label(1, y, name, 7.9, ink)
    width = (x1 - x0) * float(s["share"])
    box(x0, y - 5.6, width, 11.2, blue)
    box(x0 + width, y - 5.6, x1 - x0 - width, 11.2, violet)
    label(218, y, f"{float(s['share']):.1%}", 7.7, ink, align="right")
    for name, off, col, sym in [("whole", -4.4, teal, "o"), ("two", 4.4, ink, "D")]:
        z = next(u for u in C if u["task"] == s["task"] and u["against"] == name)
        lo, mean, hi = [px(float(z[h]) * 100 / float(s["prior"])) for h in ("lo", "delta", "hi")]
        yl = y + off
        ax.plot([lo, hi], [yl, yl], c=col, lw=1.15, solid_capstyle="butt")
        for t in [lo, hi]:
            ax.plot([t, t], [yl - 2, yl + 2], color=col, lw=0.9)
        marker(mean, yl, col, sym)
        label(491, yl, z["wins"] + " / " + z["losses"], 7.6, sub, align="center")
label((x0 + x1) / 2, 316, "Share of total gain (%)", 8, ink, align="center")
label((f0 + f1) / 2, 316, "Difference as % of initial regret", 8, ink, align="center")
line(1, 327, 516, 327)
# Microsomal clearance: physical allocation of reads. Area encodes number of reads.
title(1, 340, "d", "Reassigning 82 microsomal reads")
title(260, 340, "e", "Five discordant microsomal groups")
micro = [g for g in G if g["task"] == "micro_scaffold"]
cost = Counter(g["reads"] for g in micro)
assert cost == {0: 8, 2: 17, 3: 16} and all(g["paid"] in (set(), {1, 2}, {1, 2, 3}) for g in micro)


def flow(x, y, X, Y, width, c, lw=0):
    dx = (X - x) * 0.47
    pts = [
        (x, y),
        (x + dx, y),
        (X - dx, Y),
        (X, Y),
        (X, Y + width),
        (X - dx, Y + width),
        (x + dx, y + width),
        (x, y + width),
        (x, y),
    ]
    codes = [1, 4, 4, 4, 2, 4, 4, 4, 79]
    ax.add_patch(PathPatch(DrawPath(pts, codes), fc=c, lw=lw, ec="white"))


x = 68
X = 177
unit = 1.04
gap = 9
y = 368
label(x - 1, 357.5, "Top two", 8.1, ink, "bold", "right")
label(X + 2, 357.5, "Flexible", 8.1, ink, "bold")
a = 2 * cost[2]
b = 2 * cost[0]
c = 2 * cost[3]


def pair(x, y, a, b, side):
    label(x, y - 5, a, 7.7, ink, "bold", side)
    label(x, y + 5, b, 7.5, sub, "normal", side)


top = y + gap / 2
bridge = top + a * unit + gap
# The original reads retained in unchanged and expanded groups underlie the reassigned band.
for ly, ry, n, fill, c0 in [
    (y + b * unit + gap, top, a, "#BCD0DC", "#7192A7"),
    (y + (b + a) * unit + gap * 2, bridge + b * unit, c, "#A3BFD8", blue),
    (y, bridge, b, "#50B8C8", "#117D8B"),
]:
    if n == b:
        flow(x, ly - 0.95, X, ry - 0.95, n * unit + 1.9, "white")
    flow(x, ly, X, ry, n * unit, fill)
    box(x - 5, ly, 5, n * unit, c0)
    box(X, ry, 5, n * unit, c0)
pair(x - 10, y + b * unit / 2, "8 groups", "2 each", "right")
pair(x - 10, y + (b + a / 2) * unit + gap, "17 groups", "2 each", "right")
pair(x - 10, y + (b + a + c / 2) * unit + 2 * gap, "16 groups", "2 each", "right")
pair(X + 10, top + a * unit / 2, "17 groups", "2 each", "left")
pair(X + 10, bridge + (b + c) / 2 * unit, "16 groups", "3 each", "left")
label(x + 12, y + b * unit / 2 + 2, str(b), 8.3, ink, "bold", "center")
label(x + 12, y + (b + a / 2) * unit + gap - 1, str(a), 8.3, ink, "bold", "center")
label(x + 12, y + (b + a + c / 2) * unit + 2 * gap, str(c), 8.3, ink, "bold", "center")
label(X - 13, top + a * unit / 2 + 1, str(a), 8.3, ink, "bold", "center")
label(X - 13, bridge + (b + c) / 2 * unit + 3, str(b + c), 8.3, ink, "bold", "center")
label(
    123,
    487,
    f"{b} reads moved from {cost[0]} skips to {cost[3]} other groups.",
    7.7,
    sub,
    align="center",
)
# The only five non-tied comparisons in the endpoint (display source group ordinals + 1).
diff = [
    (g["group"] + 1, g["mix0"] - g["two"], g["reads"])
    for g in micro
    if abs(g["mix0"] - g["two"]) > 1e-10
]
diff.sort(key=lambda x: x[1], reverse=True)
assert len(diff) == 5
key(275, 357, "Skipped group", rust)
key(376, 357, "Expanded group", teal)


def tx(v):
    return 337 + 89 * v


for k in [-0.25, 0, 0.5, 1, 1.5]:
    line(tx(k), 365, tx(k), 449, sub if not k else grid, 0.7)
    label(tx(k), 456, f"{k:g}".replace("-0.", "−."), 7.4, sub, align="center")
for j, (idx, v, m) in enumerate(diff):
    yy = 373 + 16.8 * j
    label(302, yy, "G" + str(idx), 7.8, sub, align="right")
    box(tx(min(0, v)), yy - 5.1, abs(tx(v) - tx(0)), 10.2, teal if m else rust)
    label(tx(v) + 4 if v > 0 else tx(0) + 4, yy, signed(v, 3), 7.7, ink)
label(396, 469, "Flexible − Top two (asinh units)", 8, ink, align="center")
delta = sum(d for j, d, m in diff) / len(micro)
label(
    394,
    487,
    f"{len(micro) - len(diff)} ties     ·     mean difference  {signed(delta, 5)}",
    8,
    ink,
    "bold",
    "center",
)

finish(fig, "FigS5", FONT_SCALE)
