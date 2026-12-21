"""FigS2. Flavone positions and conformers. See Data_Map.csv for source files."""

from _render import get_inputs, finish
import csv
import json
from collections import Counter
import numpy as np
import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.patches import Circle, Rectangle

INPUTS = get_inputs("FigS2")
ACCENT = "#007E83"
FONT_SCALE = 1.0


DATA = INPUTS / "initial/data/f4"


def read(s):
    return list(csv.DictReader((DATA / (s + ".csv")).open(encoding="utf8")))


data = json.loads((DATA / "positions.json").read_text(encoding="utf-8"))
ords = read("orders")
sums = read("summary")
cts = read("contrast")
figw = 518.4
figh = 465
ink = "#14344A"
teal = ACCENT
sky = "#50B8C8"
blue = "#3C6FA3"
rust = "#DE7149"
violet = "#8068A7"
grey = "#536D7D"
grid = "#DFEBF0"
pale = "#F0F6F8"
mpl.rcParams.update(
    {
        "font.family": "DejaVu Sans",
        "font.size": 8,
        "pdf.fonttype": 42,
        "text.color": ink,
        "axes.linewidth": 0.5,
        "savefig.facecolor": "white",
    }
)
fig = plt.figure(figsize=(figw / 72, figh / 72))
a = fig.add_axes([0, 0, 1, 1])
a.set(xlim=(0, figw), ylim=(figh, 0))
a.axis("off")


def txt(x, y, t, c=ink, fs=8, h="left", w="normal", **kw):
    return a.text(x, y, t, color=c, fontsize=fs, ha=h, va="center", weight=w, **kw)


def line(x, y, u, v, c=grid, l=0.65, **kw):
    a.plot([x, u], [y, v], color=c, lw=l, solid_capstyle="round", **kw)


def rect(x, y, w, h, c, z=0):
    a.add_patch(Rectangle((x, y), w, h, facecolor=c, lw=0, zorder=z))


def dot(x, y, r, c, ec="none", lw=0.7):
    a.add_patch(Circle((x, y), r, facecolor=c, edgecolor=ec, lw=lw, zorder=3))


def title(x, y, k, t):
    txt(x, y, k, fs=12, w="bold")
    txt(x + 15, y + 0.8, t, fs=9.3, w="bold")


def val(v):
    return f"{float(v):.3f}"


title(2, 9, "a", "Eight hydroxyl positions on flavone")
xy = np.array(data["coords"]) * [14.9, -14.9] + [99, 81]
atoms = data["atoms"]
# Kekule orders from the actual parent, with ring double bonds displaced inward.
for i, j, w in data["bonds"]:
    x = xy[i]
    y = xy[j]
    d = y - x
    t = d / np.linalg.norm(d)
    n = np.array([-t[1], t[0]])
    x = x + t * (5.0 if atoms[i] == "O" else 0)
    y = y - t * (5.0 if atoms[j] == "O" else 0)
    if w == 1:
        line(*x, *y, ink, 1.15)
    else:
        r = next((r for r in data["rings"] if i in r and j in r), None)
        if r:
            if np.dot(xy[r].mean(axis=0) - x, n) < 0:
                n *= -1
            line(*x, *y, ink, 1.15)
            line(*(x + n * 3 + t * 2.7), *(y + n * 3 - t * 2.7), ink, 1)
        else:
            for k in (-1, 1):
                line(*(x + k * n * 1.35), *(y + k * n * 1.35), ink, 1.05)
for i, s in enumerate(atoms):
    if s == "O":
        txt(*xy[i], "O", "#B45636", 9.5, "center", "bold")
# Site letters follow the actual within-group index. The two phenyl symmetry mates are implicit.
for i, o in enumerate(data["entries"]):
    k = o["atom"]
    u = xy[k]
    v = sum((u - xy[r] for r, t, w in data["bonds"] if t == k), np.zeros(2)) + sum(
        (u - xy[t] for r, t, w in data["bonds"] if r == k), np.zeros(2)
    )
    t = v / np.linalg.norm(v)
    v = u + 18 * t
    line(*u, *(v - 6 * t), teal, 0.95, ls=(0, (2, 1.6)))
    dot(*v, 6.9, "#D6F0EF", teal)
    txt(*v, chr(65 + i), teal, 8, "center", "bold", zorder=4)
txt(101, 143, "One –OH per product   ·   SangsterLogP", grey, 8, "center")
title(219, 9, "b", "Predicted pairs and recorded partitioning")
x0 = 327.2
dx = 23.55
q = ords[0]
assert (q["src"], q["group"], q["n"]) == ("site", "0", "8")
for k, o in enumerate(data["entries"]):
    x = x0 + k * dx
    txt(x, 26, chr(65 + k), teal, 8.5, "center", "bold")
    txt(
        x,
        39,
        "%.2f" % o["logP"],
        ink,
        8,
        "center",
        "bold" if o["logP"] == min(z["logP"] for z in data["entries"]) else "normal",
    )
txt(221, 26, "Site", grey)
txt(221, 39, "Observed log P ↓", grey)
for src in ("site", "aq"):
    u = data["ties"][src]
    assert u["menus"] == u["old_ties"] and u["new_top_ties"] == 0
txt(221, 53, "Original predictor")
rect(x0 - 11, 46.9, 7 * dx + 22, 12.2, "#EDE8F5")
txt(x0 + 3.5 * dx, 53, "All eight predictions tied", "#604885", 7.7, "center", "bold")
for j, (pol, label) in enumerate(
    [
        ("common", "Morgan"),
        ("plus_path", "Morgan + 2D"),
        ("plus_mean", "Morgan + 3D"),
        ("plus_draw1", "Morgan + 3D₁"),
        ("plus_draw2", "Morgan + 3D₂"),
    ]
):
    sel = list(map(int, q[pol].split(".")))
    y = 66.7 + 13.6 * j
    txt(221, y, label)
    for k in range(8):
        x = x0 + k * dx
        rect(
            x - 11,
            y - 6.03,
            22,
            12.06,
            teal if k == sel[0] else "#95D5DF" if k == sel[1] else "#EAF2F5",
        )
        if k in sel:
            txt(x, y, str(sel.index(k) + 1), "white" if k == sel[0] else ink, 8, "center", "bold")
for j, (u, c, t) in enumerate(
    [
        (221, teal, "Ranked first"),
        (312, "#95D5DF", "Ranked second"),
        (423, "#EAF2F5", "Unselected"),
    ]
):
    rect(u, 135, 9, 9, c)
    txt(u + 13, 139.5, t, grey, 7.8)
line(2, 156, 516, 156)
title(2, 170, "c", "Mean regret after two measurements")
title(274, 170, "d", "Change from 2D to 3D atom pairs")
# Each column shows a separate property, with log-scale units specific to that property.
arms = [
    ("common", "Morgan"),
    ("path", "2D pairs"),
    ("mean", "3D pairs"),
    ("plus_path", "Morgan + 2D"),
    ("plus_mean", "Morgan + 3D"),
]
for i, (arm, label) in enumerate(arms):
    y = 208 + i * 17.2
    txt(4, y, label)
for src, x, c, n in [("site", 82, blue, "Partitioning"), ("aq", 180, teal, "Solubility")]:
    txt(x + 38, 190, n, c, 8.2, "center", "bold")
    for i, (arm, label) in enumerate(arms):
        r = next(
            r
            for r in sums
            if r["src"] == src
            and r["pool"] == "all"
            and r["policy"] == arm
            and r["per_group"] == "2"
        )
        v = float(r["regret"])
        u = v / 0.18 * 53
        y = 208 + i * 17.2
        rect(x, y - 3.1, 53, 6.2, pale)
        rect(x, y - 3.1, u, 6.2, c)
        txt(x + 83, y, val(v), ink, 7.7, "right")
    for t in [0, 0.09, 0.18]:
        u = x + t / 0.18 * 53
        line(u, 285, u, 288, grey)
        txt(u, 295, "0" if not t else str(t), grey, 7.1, "center")
    line(x, 285, x + 53, 285, grey)
txt(120, 309, "Mean regret in log units", grey, 8, "center")
u0 = 334
u1 = 508


def X(v):
    return u0 + (v + 0.06) / 0.08 * (u1 - u0)


for t in [-0.06, -0.04, -0.02, 0, 0.02]:
    x = X(t)
    line(x, 196, x, 284, ink if t == 0 else grid, 0.75, ls="--" if t == 0 else "-")
    txt(x, 295, "0" if not t else f"{t:.2f}".replace("-", "−"), grey, 7.2, "center")
line(u0, 285, u1, 285, grey)
for j, (p, c, label) in enumerate(
    [("mean", "path", "Pairs alone"), ("plus_mean", "plus_path", "Added to Morgan")]
):
    txt(
        277,
        189 + j * 48,
        label,
        ink,
        8.1,
        w="bold",
        bbox=dict(facecolor="white", edgecolor="none", pad=1),
    )
    for i, (s, col, t) in enumerate([("site", blue, "Partitioning"), ("aq", teal, "Solubility")]):
        y = 205 + j * 48 + i * 16
        r = next(
            z
            for z in cts
            if z["src"] == s
            and z["policy"] == p
            and z["control"] == c
            and z["per_group"] == "2"
            and z["pool"] == "all"
        )
        l, v, h = [X(float(r[k])) for k in ["lo", "delta", "hi"]]
        txt(277, y, t, col, 7.7)
        line(l, y, h, y, col, 1.45)
        for x in [l, h]:
            line(x, y - 2.6, x, y + 2.6, col, 1)
        dot(v, y, 3.6, col, "white", 0.7)
txt(418, 309, "3D minus 2D regret in log units", grey, 8, "center")
line(2, 320, 516, 320)
title(2, 333, "e", "Single-conformer refits by group")
title(318, 333, "f", "Changes in the top two")
colors = ["#D5E6ED", blue, teal, rust]
for src, yy, binx, desc in [("site", 348, 426, "Partitioning"), ("aq", 428, 493, "Solubility")]:
    rows = [q for q in ords if q["src"] == src]
    types = []
    for j, o in enumerate(rows):
        v, w = [o[h].split(".") for h in ("plus_draw1", "plus_draw2")]
        kind = int(v[0] != w[0]) + 2 * int(set(v) != set(w))
        types.append(kind)
        row, jj = divmod(j, 42)
        rect(4 + jj * 7.08, yy + row * 7.08, 6.45, 6.45, colors[kind])
    end = yy + 7.08 * (1 + (len(rows) - 1) // 42)
    txt(4, end + 6.5, f"{desc}   ·   {len(rows)} groups", grey, 7.8)
    ct = Counter(types)
    txt(binx, 354, "log P" if src == "site" else "log S", ink, 8.5, "center", "bold")
    for i in range(4):
        txt(binx, 370 + i * 15, str(ct[i]), ink, 8.2, "center")
    changed = ct[2] + ct[3]
    assert changed == dict(site=85, aq=11)[src]
    txt(binx, 438, f"{changed}/{len(rows)}", ink, 8, "center", "bold")
    txt(binx, 453, f"{changed / len(rows):.1%}", teal, 9.3, "center", "bold")
for i, lab in enumerate(["Same order", "Order swap", "Partner only", "Leader + set"]):
    y = 370 + i * 15
    rect(320, y - 4.5, 9, 9, colors[i])
    txt(334, y, lab, ink, 7.9)
line(320, 426, 513, 426)
txt(320, 438, "Pair changed", ink, 8, w="bold")
txt(320, 453, "Share", grey, 8)

finish(fig, "FigS2", FONT_SCALE)
