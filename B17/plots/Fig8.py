"""Fig8. Tolerance curves, penalty sensitivity and realized gain. See Data_Map.csv for source files."""

from _render import get_inputs, finish
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
import numpy as np
import csv

INPUTS = get_inputs("Fig8")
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
lab = ["Earlier 68", "Inclusive 121", "Strict 118"]
f = plt.figure(figsize=(8.45, 4.92))
a = f.add_axes([0.095, 0.60, 0.378, 0.281])
b = f.add_axes([0.582, 0.60, 0.38, 0.281])
c = f.add_axes([0.15, 0.119, 0.733, 0.285])
tag(a, "a", "Where coverage changes")
tag(b, "b", "Sensitivity to the penalty")
for x in (a, b):
    style(x, "y")
    x.axhline(0, color=grey, lw=0.8)
sl = {r["panel"]: r for r in read("checks/slopes.csv")}
for i, (panelname, source, label, color) in enumerate(
    [
        ("ExternalPapp", "bridge/losses/ExternalPapp.csv", "Earlier 68", teal),
        ("PappExtra", "new/losses/PappExtra.csv", "Inclusive 121", "#8f9da6"),
        ("PappStrict", "strict/losses/PappExtra.csv", "Strict 118", navy),
    ]
):
    raw = read(source)
    base, new = [
        np.array([float(r["regret"]) for r in raw if r["policy"] == p])
        / float(pol[panelname, "two"]["scale"])
        for p in ["two", "new"]
    ]
    cuts = np.unique(np.r_[0, base, new])
    y = np.mean(new[:, None] <= cuts, axis=0) - np.mean(base[:, None] <= cuts, axis=0)
    r = sl[panelname]
    assert abs(y[:-1] @ np.diff(cuts) - float(r["linear_gain"])) < 1e-10
    if i != 1:
        a.step(cuts, y * 100, where="post", label=label, color=color, lw=1.35)
        if i == 2:
            a.fill_between(cuts, 100 * np.minimum(y, 0), 0, step="post", color="#f7cdb9")
    t = np.linspace(1, 3, 100)
    m = (
        float(r["linear_gain"])
        - (t - 1) * float(r["negative_area"])
        + min(float(r["hit_difference"]), 0)
    )
    b.plot(t, m, color=color, lw=1.7, label=label, ls="--" if i == 1 else "-")
    if i:
        b.plot(float(r["slope_zero"]), 0, "o", color=color, ms=4.2)
a.set(xlabel="Tolerance in scale units", ylabel="Coverage change (pp)", ylim=(-5, 15))
a.legend(fontsize=8.4, loc="upper right")
b.set(xlabel="Maximum slope", ylabel="Least gain", ylim=(-0.049, 0.111))
b.text(1.19, 0.019, "1.197", ha="center", fontsize=8.6, color=navy)
b.text(2.37, 0.013, "2.280", ha="center", fontsize=8.6, color=grey)
b.text(1.12, 0.065, "Earlier 68", fontsize=8.8, color=teal)
c.text(-0.09, 1.16, "c", color=teal, fontsize=13, fontweight="bold", transform=c.transAxes)
c.text(
    -0.04,
    1.16,
    "From the priced forecast to the recorded least gain",
    fontsize=10.6,
    fontweight="bold",
    transform=c.transAxes,
)
keys = [
    "priced",
    "unprice",
    "expansion_error",
    "skip_effect",
    "area_effect",
    "hit_effect",
    "recorded",
]
rows = [
    next(r for r in read("m16/results/panels.csv") if r["id"] == k)
    for k in ["Papp", "ExternalPapp"]
] + [
    next(r for r in read("m16/" + folder + "/panels.csv") if r["id"] == "PappExtra")
    for folder in ["new_results", "strict_results"]
]
vals = np.array([[float(r[y]) for y in keys] for r in rows])
assert np.abs(vals[:, 0:6].sum(axis=1) - vals[:, -1]).max() < 1e-10
cmap = LinearSegmentedColormap.from_list(
    "sea", ["#ad401e", "#f3c4a7", "#fffdf8", "#a5ded9", "#006b70"]
)
c.imshow(vals, cmap=cmap, vmin=-0.1, vmax=0.1, aspect="auto")
for j in range(len(rows)):
    for i in range(7):
        v = vals[j, i]
        c.text(
            i,
            j,
            f"{v:+.3f}".replace("-", "−") if abs(v) > 0.00049 else "0",
            ha="center",
            va="center",
            fontsize=9,
            color="white" if abs(v) > 0.075 else ink,
            fontweight="bold" if i in [0, 6] else "normal",
        )
c.set(
    yticks=range(4),
    yticklabels=["Replay 74"] + lab,
    xticks=range(7),
    xticklabels=["Forecast", "Unprice", "Expand", "Skip", "Area", "Hits", "Recorded"],
)
for z in [0.5, 5.5]:
    c.axvline(z, color="white", lw=3)
c.tick_params(length=0)

finish(f, "Fig8", FONT_SCALE)
