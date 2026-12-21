"""FigS1. Reference design and cost scenarios. See Data_Map.csv for source files."""

from _render import get_inputs, finish
import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.patches import Patch, Rectangle
from decimal import Decimal as D, ROUND_HALF_UP

INPUTS = get_inputs("FigS1")
ACCENT = "#007E83"
FONT_SCALE = 1.0


FIG_DATA = INPUTS / "initial/data/fs1"


def read(s):
    return pd.read_csv(FIG_DATA / (s + ".csv"))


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
mpl.rcParams.update(
    {
        "font.size": 8,
        "font.family": "DejaVu Sans",
        "text.color": ink,
        "axes.labelcolor": ink,
        "axes.labelsize": 8.4,
        "xtick.color": muted,
        "ytick.color": muted,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.edgecolor": "#AEC2C9",
        "axes.linewidth": 0.66,
        "xtick.major.size": 2,
        "ytick.major.size": 2,
        "pdf.fonttype": 42,
        "axes.titleweight": "bold",
        "axes.titlecolor": ink,
        "axes.titlesize": 9.2,
        "axes.axisbelow": True,
        "lines.linewidth": 1.4,
        "mathtext.fontset": "dejavusans",
    }
)
W, H = 7.2, 6.8
f = plt.figure(figsize=(W, H), facecolor="white")


def ax(x, y, w, h):
    return f.add_axes([x / W, 1 - (y + h) / H, w / W, h / H])


def label(x, y, s, **kw):
    return f.text(x / W, 1 - y / H, s, va="center", **kw)


def head(x, y, l, title):
    label(x, y, l, fontsize=12, weight="bold")
    label(x + 0.209, y + 0.012, title, fontsize=9.4, weight="bold")


def legend(x, y, markers, col=1, gap=0.85, fs=7.75):
    f.legend(
        handles=markers,
        ncols=col,
        loc="center",
        bbox_to_anchor=(x / W, 1 - y / H),
        frameon=False,
        fontsize=fs,
        columnspacing=gap,
        handlelength=1.38,
        handletextpad=0.25,
        labelspacing=0.32,
    )


def point(c, m, l):
    return Line2D([], [], color=c, ls="none", label=l, marker=m, ms=5)


head(0.024, 0.125, "a", "Reference design in development")
dev = read("development")
a = ax(1.05, 0.545, 2.336, 1.28)
a.set(
    xlim=(0.119, 0.219),
    xticks=[0.12, 0.14, 0.16, 0.18, 0.20],
    yticks=[],
    ylim=(3.53, -0.53),
    xlabel="Mean regret (log units)",
)
a.spines["left"].set_visible(False)
a.grid(axis="x", lw=0.65, color=grid)
colors = [blue, rust, teal]
legend(
    1.79,
    0.377,
    [point(c, m, l) for c, m, l in zip(colors, "s^o", ["Greedy D", "Exchange D", "Agreement"])],
    3,
)
a.axhline(1.5, lw=0.8, color=grid)
for i, (src, kind) in enumerate(
    [
        ("Townsend", "Repeated"),
        ("Townsend", "Sublibrary"),
        ("Kelly", "Repeated"),
        ("Kelly", "Sublibrary"),
    ]
):
    r = dev[(dev.study == src) & (dev.split == kind)].set_index("method").regret
    a.text(0.115, i - 0.117, src, ha="right", va="center", weight="bold", fontsize=7.75)
    a.text(
        0.115,
        i + 0.214,
        "Five-fold" if kind == "Repeated" else "Sublibrary",
        ha="right",
        va="center",
        fontsize=7.32,
        color=muted,
    )
    x = [r.greedy, r.exchange, r.leading_exchange]
    a.plot([min(x), max(x)], [i, i], lw=1.1, color="#8AA7B5")
    a.vlines([x[0], x[2]], [i - 0.202, i], [i, i + 0.202], color="#8AA7B5", lw=0.8)
    for j, (u, c, m) in enumerate(zip(x, colors, "s^o")):
        a.scatter(u, i + (j - 1) * 0.202, s=27, marker=m, fc=c, ec="white", lw=0.45, zorder=5)
head(3.70, 0.125, "b", "Reference transfer across eight teams")
b = ax(4.861, 0.556, 2.30, 1.51)
u = read("teams")
assert list(u.n) == [23, 21, 20] and list(u.products) == [46, 42, 40]
r = u[["greedy", "exchange", "nested", "agreement", "NH", "plus"]].to_numpy().T
cmap = LinearSegmentedColormap.from_list("loss", ["#EFF8FA", "#ADE0DE", "#5DADC2", "#24567A"])
b.pcolormesh(
    np.arange(4) - 0.5,
    np.arange(7) - 0.5,
    r,
    cmap=cmap,
    vmin=0.03,
    vmax=0.118,
    edgecolors="white",
    lw=1.2,
)
b.set_xlim(-0.54, 2.54)
b.set_ylim(5.56, -0.54)
b.axis("off")
for i, s in enumerate(["Original", "Revised", "Omit Ly"]):
    b.text(
        i,
        -1.22,
        s,
        ha="center",
        va="center",
        fontsize=7.8,
        weight="bold",
        color=teal if i == 1 else ink,
    )
    b.text(
        i, -0.77, str(u.n[i]) + " choices", ha="center", va="center", fontsize=7.28, color=muted
    )
for j, s in enumerate(
    ["Greedy D", "Exchange D", "Nested D", "Agreement", "NH alone", "NH + refs."]
):
    b.text(-0.58, j, s, ha="right", va="center", fontsize=7.8)
    for i, v in enumerate(r[j]):
        vstr = str(D(str(v)).quantize(D(".00001"), rounding=ROUND_HALF_UP))
        b.text(
            i,
            j,
            vstr,
            ha="center",
            va="center",
            fontsize=7.7,
            color="white" if v > 0.095 else ink,
            weight="bold" if i == 1 else "normal",
        )
b.add_patch(Rectangle((0.51, -0.49), 0.98, 5.98, fc="none", ec=teal, lw=0.94))
# Access to direct and reference measurements at increasing target prices.
head(0.024, 2.464, "c", "Knowledge gradient")
head(3.70, 2.464, "d", "Variance reduction")
prices = read("prices")
assert prices.shape[0] == 35
x = np.arange(5)
price = [1, 2, 3, 4, 8]


def get(arm, key="regret"):
    return prices[prices.policy == arm].set_index("price").loc[price, key].to_numpy()


assert np.allclose(get("raw"), u.NH[1])
vals = get("raw")[0] * 1000
for pos, j, method in [(0.55, 0, "KG"), (4.235, 1, "V")]:
    v = ax(pos, 2.957, 2.897, 1.207)
    v.set(
        xticks=x,
        xticklabels=price,
        yticks=[0, 10, 20, 30, 40],
        ylim=(0, 44),
        xlim=(-0.32, 4.32),
        xlabel="Target / reference unit price",
        ylabel="Regret (10⁻³ log units)",
    )
    v.grid(axis="y", color=grid, lw=0.6)
    h = []
    h.append(v.axhline(vals, color=ink, ls=(0, (3, 2.8)), lw=1.05, label="NH alone", zorder=2))
    ref = get("reference_" + method) * 1000
    assert np.allclose(ref, ref[0])
    h.append(
        v.scatter(
            x - 0.185,
            ref,
            fc="white",
            ec=violet,
            marker="D",
            s=20,
            lw=1.1,
            zorder=3,
            label="References only",
        )
    )
    v.plot(x, get("direct_" + method) * 1000, color=rust, zorder=4, lw=1.15)
    h.append(
        v.scatter(
            x,
            get("direct_" + method) * 1000,
            marker="s",
            s=38,
            ec=rust,
            fc="white",
            zorder=5,
            lw=1.05,
            label="Targets only",
        )
    )
    v.plot(x, get("joint_" + method) * 1000, color=teal, lw=1.15, zorder=4)
    h.append(
        v.scatter(
            x,
            get("joint_" + method) * 1000,
            marker="o",
            s=14,
            fc=teal,
            ec="none",
            zorder=6,
            label="Joint access",
        )
    )
legend(3.64, 2.718, h, 4, 2.5, 8.15)
# Product mix with prices applied to direct targets.
head(0.024, 4.778, "e", "Spending under joint access")
e = ax(0.555, 5.282, 2.90, 1.075)
e.set(
    xticks=x,
    xticklabels=price,
    yticks=[0, 2, 4, 6, 8, 10],
    xlim=(-0.51, 4.51),
    ylim=(0, 10.2),
    ylabel="Mean spend (units)",
    xlabel="Target / reference unit price",
)
e.grid(axis="y", lw=0.6, color=grid)
for offset, method in [(-0.176, "KG"), (0.176, "V")]:
    p = "joint_" + method
    t = get(p, "direct") * np.array(price)
    r = get(p, "refs")
    assert np.allclose(t + r, get(p, "spend")) and r[0] == 0
    e.bar(x + offset, t, width=0.298, fc=teal)
    e.bar(x + offset, r, width=0.298, fc="#A8D9EC", bottom=t)
legend(
    1.91, 5.03, [Patch(fc=teal, label="Targets"), Patch(fc="#A8D9EC", label="References")], 2, 1.45
)
e.text(0, 9.63, "KG   V", ha="center", va="top", fontsize=7.2, weight="bold")
for off in [-0.176, 0.176]:
    e.annotate(
        "",
        xy=(off, 4.16),
        xytext=(off, 8.4),
        arrowprops=dict(arrowstyle="-|>", lw=0.78, color=muted, mutation_scale=6, shrinkB=0),
    )
head(3.70, 4.778, "f", "Updating the same historical lists")
h = read("cap")
assert np.allclose([h.complete.mean(), h.partial.mean()], [0.011094, 0.009757], atol=6e-7)
q = ax(4.235, 5.282, 2.897, 1.075)
q.set(
    xticks=h.cap,
    yticks=[0, 10, 20, 30],
    xlim=(1.4, 16.6),
    ylim=(0, 32),
    xlabel="Maximum reads per team",
    ylabel="Regret (10⁻³ log units)",
)
q.grid(axis="y", lw=0.6, color=grid)
q.fill_between(h.cap, 1000 * h.partial, 1000 * h.complete, fc="#C1E8E9")
q.plot(
    h.cap,
    1000 * h.complete,
    lw=1.4,
    marker="s",
    ms=4.1,
    mfc="white",
    mew=1.1,
    color=blue,
    label="Complete only",
)
q.plot(
    h.cap,
    1000 * h.partial,
    lw=1.4,
    marker="o",
    ms=3.8,
    mec="white",
    mew=0.46,
    color=teal,
    label="Partial allowed",
)
legend(5.71, 5.03, q.lines, 2, 1.38)

finish(f, "FigS1", FONT_SCALE)
