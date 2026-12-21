"""Fig5. Randomization and forecast protection. See Data_Map.csv for source files."""

from _render import get_inputs, finish
import csv
import json
import numpy as np
from matplotlib import pyplot as plt
from matplotlib.patches import Rectangle
from matplotlib.lines import Line2D
from matplotlib.colors import LinearSegmentedColormap

INPUTS = get_inputs("Fig5")
ACCENT = "#007E83"
FONT_SCALE = 1.0


root = INPUTS / "initial/Validation"
ink, teal, violet = "#14344A", ACCENT, "#8068A7"
red, grey, rule = "#C95636", "#526F83", "#D7E5EB"
plt.rcParams.update(
    {
        "font.family": "DejaVu Sans",
        "font.size": 7.7,
        "pdf.fonttype": 42,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.edgecolor": "#ABC3CE",
        "axes.linewidth": 0.55,
        "xtick.labelsize": 7.3,
        "ytick.labelsize": 7.3,
        "ytick.color": grey,
        "xtick.color": grey,
        "xtick.major.size": 2,
        "ytick.major.size": 2,
        "axes.labelcolor": ink,
        "text.color": ink,
        "axes.axisbelow": True,
        "axes.labelpad": 2.3,
        "mathtext.default": "regular",
    }
)
fig = plt.figure(figsize=(7.2, 6.8), facecolor="white")
# Positions are specified in typographic points from the upper left of the page.
W, H = 7.2 * 72, 6.8 * 72


def axes(x, y, w, h):
    return fig.add_axes([x / W, 1 - (y + h) / H, w / W, h / H])


def txt(x, y, label, sz=7.7, c=ink, weight="normal", ha="left", **kw):
    return fig.text(
        x / W, 1 - y / H, label, ha=ha, va="center", size=sz, color=c, weight=weight, **kw
    )


def head(x, y, letter, title):
    txt(x, y - 0.5, letter, 12, weight="bold")
    txt(x + 15, y, title, 9.2, weight="bold")


def line(x0, y0, x1, y1, c=rule, lw=0.65, **kw):
    fig.add_artist(
        Line2D(
            [x0 / W, x1 / W],
            [1 - y0 / H, 1 - y1 / H],
            color=c,
            lw=lw,
            transform=fig.transFigure,
            **kw,
        )
    )


def rect(x, y, w, h, c):
    fig.add_artist(
        Rectangle(
            (x / W, 1 - (y + h) / H),
            w / W,
            h / H,
            transform=fig.transFigure,
            facecolor=c,
            edgecolor="none",
            zorder=0,
        )
    )


def marker(x, y, symbol, fc, ec, size=5):
    fig.add_artist(
        Line2D(
            [x / W],
            [1 - y / H],
            transform=fig.transFigure,
            marker=symbol,
            mfc=fc,
            mec=ec,
            mew=0.8,
            ms=size,
            ls="none",
        )
    )


def read_csv(filename):
    with (root / "checker" / filename).open(newline="", encoding="utf8") as f:
        return list(csv.DictReader(f))


# Read the protocol's primary endpoint first, then the remaining ridge fits and
# the paired model sensitivity. The final row reuses the first row's groups.
ids = ["Papp", "Efflux", "KSOL", "HLM", "MLM", "BioSOL", "BioHLM", "BioER", "Papp_ET"]
names = ["Papp", "Efflux ratio", "KSOL", "HLM", "MLM", "Solubility", "HLM", "Efflux ratio", "Papp"]
sources = {0: "ExpansionRx", 5: "Biogen", 8: "Exp. · ET"}
intervals = {
    r["id"]: r
    for r in read_csv("intervals.csv")
    if (r["A"], r["B"], r["metric"]) == ("robust", "two", "advantage")
}
audits = {(r["id"], r["policy"]): r for r in read_csv("audit.csv")}
weights = [0, 1, 5, 10, 20]
gain = np.zeros((9, 5))
omitted = np.zeros_like(gain)
observed, groups = [], []
for i, e in enumerate(ids):
    nominal, extra = (
        json.loads((root / d / (e + ".json")).read_text(encoding="utf-8"))
        for d in ("frozen", "extra")
    )
    assert nominal["id"] == extra["id"] == e and nominal["groups"] == extra["groups"]
    g = len(nominal["groups"])
    groups.append(g)
    for j, pct in enumerate(weights):
        f, k = (nominal, "robust") if j == 0 else (extra, "box" + str(pct))
        cert = f["certificates"][k]
        plan = f["policies"][k]
        assert abs(sum(a["weight"] for a in plan) - 1) < 1e-9
        assert all(len(a["sets"]) == g and sum(map(len, a["sets"])) == 2 * g for a in plan)
        gain[i, j] = cert["lower"]
        omitted[i, j] = sum(a["weight"] * sum(1 not in s for s in a["sets"]) / g for a in plan)
        if j:
            assert abs(omitted[i, j] - cert["Q"]) < 1e-9
        else:
            assert np.isclose(
                gain[i, j], cert["P"] - 3 * cert["N"] + min(0, cert["hit_change"]), atol=1e-10
            )
        assert int(audits[e, k]["groups"]) == g
    r = intervals[e]
    assert abs(float(r["estimate"]) - float(audits[e, "robust"]["advantage"])) < 1e-10
    observed.append([float(r[k]) for k in ("estimate", "low", "high")])
assert set(intervals) == set(ids)
assert np.isfinite(gain).all() and gain.min() >= 0 and omitted.min() >= 0
observed = np.asarray(observed)

# A. Read a leader and one challenger. The three rows represent 2, 3 and 1 draws.
scores = np.array([[0, 4, -5, -5], [0, -3, 3, -5], [0, -3, -5, 15]])
freq = np.array([2, 3, 1])
means = freq @ scores / freq.sum()
assert np.all(np.diff(means) < 0)
regrets = scores.max(axis=1)[:, None] - np.maximum(scores[:, 0:1], scores[:, 1:])
head(4, 10, "a", "Synthetic scores for four candidates")
txt(5, 28, "Chance", 7.25, grey, "bold")
txt(98, 28, "Scenario score", 7.5, ink, "bold", "center")
txt(200, 28, "Plan regret", 7.5, ink, "bold", "center")
line(43, 36, 152, 36, grey)
line(160, 36, 240, 36, grey)
cols = [56, 84, 112, 140, 172, 200, 228]
for x, l in zip(cols, ["L", "A", "B", "C", "LA", "LB", "LC"]):
    txt(x, 44, l, 7.8, ink, "bold", "center")
for i, prob in enumerate(freq):
    y = 61 + 19 * i
    txt(21, y, str(prob) + "/6", 8, ink, "normal", "center")
    for j, (x, v) in enumerate(zip(cols, np.r_[scores[i], regrets[i]])):
        c = "#EDF4F7" if j < 4 else {0: ACCENT, 3: "#FBE8D8", 4: "#F8D6BF", 15: "#CA5636"}[v]
        rect(x - 13, y - 8.6, 26, 17.2, c)
        txt(
            x,
            y,
            str(v).replace("-", "−"),
            8.2,
            "white" if j >= 4 and v in (0, 15) else ink,
            "bold" if j >= 4 else "normal",
            "center",
        )
txt(5, 120, "L leads on average. Top two measures L and A.", 7.7, ink)
txt(5, 133, "Zero regret means an exact hit.", 7.7, teal, "bold")

# B. Exhaustive vertex search over hit penalty and slopes, each fixed before
# the lottery draw. The two active affine pieces meet at q=1/2.
head(253, 10, "b", "A lottery beats all three fixed plans")
b = axes(294, 28, 215, 85)
q = np.linspace(0, 1, 501)
vertices = []
for h in [0, 1]:
    for s0 in [1, 3]:
        for s1 in [1, 3]:
            for s2 in [1, 3]:
                cost = (
                    h * (regrets > 0)
                    + s0 * np.minimum(regrets, 3)
                    + s1 * np.clip(regrets - 3, 0, 1)
                    + s2 * np.maximum(regrets - 4, 0)
                )
                la, lb, lc = (freq @ cost) / freq.sum()
                vertices.append(la - q * lb - (1 - q) * lc)
curve = np.min(vertices, axis=0)
assert np.allclose(curve[[0, 250, -1]], [-1 / 3, 1 / 6, -1 / 2])
assert np.argmax(curve) == 250
b.set(
    xlim=(-0.018, 1.018),
    ylim=(-0.56, 0.285),
    xticks=[0, 0.25, 0.5, 0.75, 1],
    xticklabels=["0", "¼", "½", "¾", "1"],
    yticks=[-0.5, -0.25, 0, 0.25],
    yticklabels=["−½", "−¼", "0", "¼"],
    ylabel="Worst gain",
)
b.grid(axis="y", lw=0.55, c=rule)
b.axhline(0, color=ink, lw=0.85, ls=(0, (3, 2)))
for mask, color in ((curve >= 0, teal), (curve <= 0, red)):
    b.fill_between(q, 0, curve, where=mask, interpolate=True, color=color, alpha=0.17, lw=0)
    b.plot(q, np.where(mask, curve, np.nan), lw=1.7, color=color)
b.plot([0.5, 0.5], [-0.56, 1 / 6], ls=(0, (2, 2)), lw=0.75, c=teal)
b.scatter(
    [0, 0.5, 1],
    curve[[0, 250, -1]],
    s=26,
    c=[red, teal, red],
    edgecolors="white",
    lw=0.6,
    zorder=4,
)
for x, y, t, c in [
    (0.024, -0.40, "LC   −⅓", red),
    (0.54, 0.184, "+⅙", teal),
    (0.762, -0.47, "LB   −½", red),
    (0.015, 0.06, "LA", ink),
]:
    b.text(x, y, t, color=c, size=7.65, weight="bold", va="center")
txt(402, 134, "Probability of LB instead of LC", 7.8, ink, "normal", "center")
line(4, 145, 514, 145)

# C. Adverse forecast objective for the nominal policy and independent
# reconstruction on observed records. Whiskers are paired resampling ranges.
head(4, 157, "c", "Worst gain over Top two")
marker(171, 157, "D", "white", violet, 4.4)
txt(178, 157, "Forecast", 7.5, violet, "bold")
line(242, 157, 260, 157, teal, 1.05)
marker(251, 157, "o", teal, "white", 5.3)
txt(265, 157, "Observed, paired 95% interval", 7.5, teal, "bold")
txt(5, 175, "Source", 7.4, grey, "bold")
txt(67, 175, "Endpoint", 7.4, grey, "bold")
txt(133, 175, "Groups", 7.4, grey, "bold", "center")
txt(408, 175, "Forecast", 7.4, violet, "bold", "center")
txt(478, 175, "Observed", 7.4, teal, "bold", "center")
ypos = np.arange(9) * 11.45 + 189
ypos[5:] += 4.0
ypos[8:] += 4.0


def row_names(ys):
    for i, (name, y) in enumerate(zip(names, ys)):
        if i in sources:
            txt(5, y, sources[i], 7.25, ink if i != 8 else violet, "bold")
        txt(67, y, name, 7.35, ink, "bold" if i == 0 else "normal")


def row_guides(ys):
    for i in [5, 8]:
        mid = 0.5 * (ys[i - 1] + ys[i])
        line(5, mid, 513, mid, rule, 0.65)


row_names(ypos)
row_guides(ypos)
xtop, xbottom = ypos[0] - 5.9, ypos[-1] + 5.9
c = axes(159, xtop, 219, xbottom - xtop)
c.set(xlim=(-0.38, 0.223), ylim=(xbottom, xtop), yticks=[], xticks=[-0.3, -0.2, -0.1, 0, 0.1, 0.2])
c.spines["left"].set_visible(False)
c.axvline(0, c=ink, lw=0.8)
c.grid(axis="x", color=rule, lw=0.53)
for i, (y, (obs, lo, hi)) in enumerate(zip(ypos, observed)):
    txt(133, y, str(groups[i]), 7.3, grey, ha="center")
    c.hlines(y + 2.28, lo, hi, color=teal, lw=0.98)
    c.plot([lo, hi], [y + 2.28, y + 2.28], "|", ms=4, c=teal, mew=0.75)
    c.plot(obs, y + 2.28, "o", color=teal, ms=5.1, mec="white", mew=0.63)
    c.plot(gain[i, 0], y - 2.68, "D", mfc="white", ms=3.85, mec=violet, mew=1.0)
    for x, v, col in [(408, gain[i, 0], violet), (478, obs, teal)]:
        txt(
            x,
            y,
            f"{v:+.4f}".replace("-", "−"),
            7.45,
            col,
            "bold" if i == 0 else "normal",
            "center",
        )
txt(268, 322, "Dimensionless gain", 7.7, ink, ha="center")
line(4, 333, 514, 333)

# D and E. Categorical columns correspond to the specified contamination
# weights. The figures give each cell's value to avoid relying on color.
head(4, 345, "d", "Second choices omitted (%)")
head(320, 345, "e", "Forecast gain (×10⁻³)")
txt(5, 361, "Source", 7.35, grey, "bold")
txt(67, 361, "Endpoint", 7.35, grey, "bold")
y2 = np.arange(9) * 11.35 + 375
y2[5:] += 3.45
y2[8:] += 3.45
row_names(y2)
row_guides(y2)
for x0, arr, maximum, palette in [
    (121, 100 * omitted, 25, ["#E8F1F8", "#B6B8DA", "#625195"]),
    (319, 1000 * gain, 50, ["#E6F5F2", "#75C8BD", "#006468"]),
]:
    assert arr.max() <= maximum
    color = LinearSegmentedColormap.from_list("bounded", palette)
    for j, w in enumerate(weights):
        x = x0 + 19 + 38.6 * j
        txt(x, 361, f"{w}%", 7.5, grey, "bold", "center")
        for i, y in enumerate(y2):
            number = arr[i, j]
            rgb = color(number / maximum) if number > 0 else (0.963, 0.974, 0.98, 1)
            rect(x - 18.8, y - 5.25, 37.6, 10.5, rgb)
            s = "0" if number == 0 else f"{number:.1f}"
            fg = (
                "white"
                if (rgb[0] * 0.24 + rgb[1] * 0.62 + rgb[2] * 0.14) < 0.56
                else (ink if number > 0 else grey)
            )
            txt(x, y, s, 7.25, fg, "normal", "center")
txt(317, 484, "Hypothetical contamination probability", 7.6, ink, ha="center")

finish(fig, "Fig5", FONT_SCALE)
