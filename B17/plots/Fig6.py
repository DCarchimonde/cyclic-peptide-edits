"""Fig6. Thresholds for fixed and replanned designs. See Data_Map.csv for source files."""

from _render import get_inputs, finish
import csv
import json
import matplotlib as mpl
from matplotlib import pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle

INPUTS = get_inputs("Fig6")
ACCENT = "#007D81"
FONT_SCALE = 1.0


root = INPUTS / "initial"


def table(stem):
    path = root / "Diagnostics" / "replay" / (stem + ".csv")
    with path.open(encoding="utf-8-sig", newline="") as inp:
        return {r["id"]: r for r in csv.DictReader(inp)}


def read(path):
    return json.loads((root / "Validation" / path).read_text(encoding="utf8"))


def threshold(row, field):
    # Both ends of the numerical enclosure must give the printed value.
    lo, hi = [float(row[field + "_eps_" + k]) * 100 for k in ("lo", "hi")]
    assert lo <= hi and f"{lo:.3f}" == f"{hi:.3f}"
    return (lo + hi) / 2


thresholds = table("thresholds")
gains = table("crosscheck")
ids = "Papp Efflux KSOL HLM MLM BioSOL BioHLM BioER Papp_ET".split()
endpoint = [
    "Papp",
    "Efflux ratio",
    "KSOL",
    "HLM",
    "MLM",
    "Solubility",
    "HLM",
    "Efflux ratio",
    "Papp",
]
assert set(gains) == set(thresholds) == set(ids)
frozen = read("frozen/Papp.json")
witness = read("frontier/certificate/Papp.json")
assert frozen["model"] == "ridge" and witness["id"] == "Papp"
for plan in (frozen["policies"]["robust"], witness["mix"]):
    assert len(plan) == 1 and plan[0]["weight"] == 1.0
plans = [frozen["policies"]["robust"][0]["sets"], witness["mix"][0]["sets"]]
G = int(thresholds["Papp"]["G"])
omitted = [sum(1 not in choice for choice in plan) for plan in plans]
assert omitted == [int(thresholds["Papp"]["omitted"]), witness["omitted"]]
for plan in plans:
    assert len(plan) == G == 74 and sum(map(len, plan)) == 2 * G
    assert all(not s or (0 in s and len(s) > 1 and max(s) < 4) for s in plan)
assert sum(not s for s in plans[0]) == 15
changes = [j + 1 for j, s in enumerate(plans[1]) if s != [0, 1]]
assert changes == [26, 45, 68]
assert [plans[1][j - 1] for j in changes] == [[], [0, 1, 3], [0, 1, 3]]
assert abs(float(witness["eps_lower"]) - float(thresholds["Papp"]["new_policy_eps_lo"])) < 1e-11

ink, muted, dim = "#14344A", "#46637A", "#9BB3BF"
sea, aqua, blue = ACCENT, "#58B8BE", "#346BA1"
burnt, violet, rule = "#C4532F", "#785A99", "#D7E5EB"
pale, warm = "#E6F0F4", "#F9E7E1"
mpl.rcParams.update(
    {
        "font.family": "DejaVu Sans",
        "font.size": 7.3,
        "pdf.fonttype": 42,
        "svg.fonttype": "none",
        "axes.edgecolor": dim,
        "axes.linewidth": 0.55,
        "xtick.color": muted,
        "ytick.color": muted,
        "xtick.major.size": 2,
        "ytick.major.size": 0,
        "axes.axisbelow": True,
        "text.color": ink,
        "axes.labelcolor": ink,
    }
)
# Layout in typographic points, from the top left.
W, H = 468, 333
fig = plt.figure(figsize=(W / 72, H / 72), facecolor="white")


def txt(x, y, label, size=7.2, color=ink, bold=False, ha="left", **kw):
    return fig.text(
        x / W,
        1 - y / H,
        label,
        fontsize=size,
        color=color,
        ha=ha,
        weight="bold" if bold else "normal",
        va="center",
        **kw,
    )


def line(x1, y1, x2, y2, color=rule, lw=0.6, **kw):
    fig.add_artist(
        Line2D(
            [x1 / W, x2 / W],
            [1 - y1 / H, 1 - y2 / H],
            lw=lw,
            color=color,
            transform=fig.transFigure,
            **kw,
        )
    )


def rect(x, y, w, h, color, **kw):
    fig.add_artist(
        Rectangle(
            (x / W, 1 - (y + h) / H),
            w / W,
            h / H,
            facecolor=color,
            edgecolor="none",
            transform=fig.transFigure,
            **kw,
        )
    )


def mark(x, y, shape, color, ms=5):
    fig.add_artist(
        Line2D(
            [x / W],
            [1 - y / H],
            marker=shape,
            mfc=color,
            mec="white",
            mew=0.55,
            ms=ms,
            transform=fig.transFigure,
            zorder=4,
        )
    )


def title(x, y, letter, label):
    txt(x, y - 0.35, letter, 11.6, bold=True)
    txt(x + 13, y, label, 8.8, bold=True)


# a. Every column is the same group in both plans. Blank cells never encode
# measurements. The orange cell is an omitted rank-2 item, even on a skip.
title(1.5, 7, "a", "Papp purchases by predicted rank")
for x, color, label in [
    (14, blue, "Rank 1 or 2 read"),
    (86, sea, "Extra read"),
    (143, burnt, "Runner-up omitted"),
]:
    rect(x, 17, 6, 6, color)
    txt(x + 9, 20, label, 6.9, muted)
left, right = 13, 233
pitch = (right - left) / G
for p, (name, y0) in enumerate([("Frozen Robust", 42), ("Near the limit after replanning", 94)]):
    txt(left, y0 - 8, name, 7.25, ink, True)
    txt(right, y0 - 8, f"{omitted[p]}/{G} omitted", 7.1, burnt, True, "right")
    for rank in range(4):
        y = y0 + 8.5 * rank
        txt(left - 4, y + 3.75, str(rank + 1), 7.15, ink, rank == 1, "right")
        for g, selected in enumerate(plans[p]):
            color = (
                (blue if rank < 2 else sea) if rank in selected else (burnt if rank == 1 else pale)
            )
            rect(left + pitch * g, y, pitch - 0.38, 7.6, color)
for j in changes:
    x = left + pitch * (j - 0.5) - 0.19
    line(x, 128.5, x, 131.3, muted, 0.6)
    txt(x, 136.3, str(j), 7, ha="center")
txt(
    (left + right) / 2, 148.5, "Group index (74 groups in archive order)", 7.25, muted, ha="center"
)

# b. The only four signed values here are evaluated by the independent
# cross-check on the unchanged list, even at positive contamination weights.
title(250, 7, "b", "Papp gain for the frozen list")
txt(263, 20, "Least forecast gain over Top two", 7.25, muted)
ax = fig.add_axes([285 / W, 1 - 121 / H, 174 / W, 91 / H])
ax.set_ylim(-0.061, 0.037)
ax.set_xlim(-0.45, 5.45)
ax.set_xticks(range(6))
ax.set_yticks([-0.05, -0.025, 0.0, 0.025], ["−0.050", "−0.025", "0", "+0.025"])
ax.tick_params(labelsize=7.0, pad=2.2)
ax.spines[["top", "right", "left"]].set_visible(False)
ax.grid(axis="y", color=rule, linewidth=0.55)
ax.axhline(0, color=ink, lw=0.78)
for x in [0, 1, 2, 5]:
    value = float(gains["Papp"]["gain_" + ("0" if x == 0 else str(x) + "pct")])
    color = sea if value > 0 else burnt
    ax.vlines(x, 0, value, color=color, lw=1.45)
    ax.scatter([x], [value], s=29, c=color, edgecolors="white", linewidths=0.55, zorder=4)
    ax.annotate(
        f"{value:+.4f}".replace("-", "−"),
        (x, value),
        xytext=(0, 6.6) if value > 0 else (0, -7.7),
        va="center",
        ha="center",
        textcoords="offset points",
        color=color,
        fontsize=7,
        weight="bold",
    )
txt(372, 148.5, "Contamination weight (%)", 7.3, muted, ha="center")

# c. Endpoints correspond to two optimization problems, not sampling bounds.
line(1, 159, 467, 159)
title(1.5, 171, "c", "Critical weights in nine forecasts")
mark(205, 171, "o", violet, 5.9)
txt(212, 171, "Frozen Robust", 7.3, violet, True)
mark(290, 171, "D", sea, 5.3)
txt(298, 171, "Replanning allowed", 7.3, sea, True)
for x, label in [(2, "Source"), (67, "Endpoint")]:
    txt(x, 187, label, 7.1, muted, True)
txt(149, 187, "Omitted / G", 7.1, muted, True, "center")
txt(329, 187, "Critical contamination weight (%)", 7.2, muted, True, "center")
top = 201
pitchy = 13.05
x0, x1 = 189, 458
pos = lambda value: x0 + value / 10 * (x1 - x0)
rect(0.8, top - pitchy / 2, 466, pitchy, "#EBF6F6", zorder=-4)
for t in range(0, 11, 2):
    x = pos(t)
    line(x, top - pitchy / 2, x, top + 8.5 * pitchy, rule, 0.52)
    txt(x, 321.8, str(t), 7.05, muted, ha="center")
for r, key in enumerate(ids):
    assert float(gains[key]["gain_lo"]) > 0 > float(gains[key]["gain_hi"])
    row = thresholds[key]
    y = top + r * pitchy
    if r in (5, 8):
        line(1, y - pitchy / 2, 467, y - pitchy / 2)
    if r in (0, 5, 8):
        txt(
            2,
            y,
            {0: "ExpansionRx", 5: "Biogen", 8: "Exp. · ET"}[r],
            7.2,
            ink if r != 8 else violet,
            True,
        )
    txt(67, y, endpoint[r], 7.25, ink, r == 0)
    txt(149, y, f"{row['omitted']} / {row['G']}", 7.15, ink if r == 0 else muted, r == 0, "center")
    lo = threshold(row, "fixed")
    hi = threshold(row, "new_policy")
    assert lo < hi
    x, xp = pos(lo), pos(hi)
    line(x, y, xp, y, "#7AA7B4" if r == 0 else "#A8C4CF", 1.6 if r == 0 else 1.1)
    mark(x, y, "o", violet, 5.8)
    mark(xp, y, "D", sea, 5.15)
    txt(x - 5.4, y, f"{lo:.3f}", 7.1, violet, r == 0, "right")
    txt(xp + 5.4, y, f"{hi:.3f}", 7.1, sea, r == 0)
line(x0, top + 8.5 * pitchy, x1, top + 8.5 * pitchy, dim, 0.55)

finish(fig, "Fig6", FONT_SCALE)
