"""FigS4. Fixed and updated plans. See Data_Map.csv for source files."""

from _render import get_inputs, finish
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from matplotlib.ticker import FuncFormatter

INPUTS = get_inputs("FigS4")
ACCENT = "#007E83"
FONT_SCALE = 1.0


source = INPUTS / "initial/data/f6"


ranges = pd.read_csv(source / "intervals.csv")
table = pd.read_csv(source / "pkis2_regret.csv")
budgets = np.array([2, 4, 8, 16])


def matrix(arm):
    return table[[f"{arm}_{k}" for k in budgets]].to_numpy()


fixed, updated = matrix("static741"), matrix("gauss")
d = np.round(updated - fixed, 1)
n = len(d)
assert n == 406 and np.isfinite(table.to_numpy()).all()
pk = ranges.query('archive=="pkis2"').set_index("reads").loc[budgets]
assert np.allclose(d.mean(0), pk["mean"], atol=1e-9)
assert np.array_equal((d < 0).sum(0), pk.wins)
assert np.array_equal((d > 0).sum(0), pk.losses)
ink, teal, cyan, blue, rust, violet, grid = (
    "#14344A",
    ACCENT,
    "#50B8C8",
    "#3C6FA3",
    "#DE7149",
    "#8068A7",
    "#E2EDF0",
)
slate = "#456173"
soft = "#AABFCB"
grey = "#728B9D"
plt.rcParams.update(
    {
        "font.family": "DejaVu Sans",
        "font.size": 8,
        "axes.labelsize": 8,
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "text.color": ink,
        "axes.labelcolor": ink,
        "axes.edgecolor": "#A9BBCA",
        "axes.linewidth": 0.65,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "xtick.labelsize": 7.5,
        "ytick.labelsize": 7.5,
        "xtick.color": slate,
        "ytick.color": slate,
        "xtick.major.size": 2.0,
        "ytick.major.size": 2.0,
        "xtick.major.width": 0.65,
        "ytick.major.width": 0.65,
        "xtick.major.pad": 2.0,
        "ytick.major.pad": 2.0,
        "axes.axisbelow": True,
        "lines.solid_capstyle": "round",
    }
)
W, H = 518.4, 484
fig = plt.figure(figsize=(W / 72, H / 72), facecolor="white")


def ax(x, y, w, h):
    return fig.add_axes([x / W, 1 - (y + h) / H, w / W, h / H])


def txt(x, y, text, size=8, color=ink, ha="left", bold=False, **kwargs):
    return fig.text(
        x / W,
        1 - y / H,
        text,
        ha=ha,
        va="center",
        fontsize=size,
        color=color,
        fontweight="bold" if bold else "normal",
        **kwargs,
    )


def title(x, y, letter, label):
    txt(x, y, letter, 12, bold=True, color=ink)
    txt(x + 15, y + 0.5, label, 9.2, bold=True)


def key(x, y, color, name, m="s"):
    fig.add_artist(
        plt.Line2D(
            [x / W],
            [1 - y / H],
            marker=m,
            markersize=6,
            markeredgewidth=0,
            markerfacecolor=color,
            transform=fig.transFigure,
            ls="none",
            zorder=9,
        )
    )
    txt(x + 6, y, name, 7.4, color=slate)


def signed(v, nd=2):
    return ("−" if v < 0 else "+") + f"{abs(v):.{nd}f}"


def budget_labels(a):
    a.set(xticks=np.arange(4), xticklabels=budgets, xlim=(-0.47, 3.47))
    a.set_xlabel("Reads per assay", labelpad=2)
    a.tick_params(axis="x", length=0, pad=3.4)


def intervals():
    for j, (s, name, bounds, ticks, unit) in enumerate(
        [
            ("davis", "Davis", (-0.132, 0.021), [-0.12, -0.08, -0.04, 0], "p$K_d$"),
            ("kiba", "KIBA", (-0.17, 0.06), [-0.15, -0.10, -0.05, 0, 0.05], "score"),
            ("pkis2", "PKIS2", (-3.9, 1.55), [-3, -2, -1, 0, 1], "pp"),
        ]
    ):
        r = ranges[ranges.archive == s].sort_values("reads")
        x = 3 + 173 * j
        title(x, 8, "abc"[j], name)
        txt(
            x + 161,
            8.5,
            f"{r.n.iloc[0]} " + ("assays" if j == 2 else "targets"),
            7.5,
            ha="right",
            color=slate,
        )
        note = "Primary at 8 reads" if j == 2 else "Post hoc at 8 reads"
        txt(x + 15, 22, note, 7.3, color=teal if j == 2 else slate)
        txt(x + 161, 22, signed(r["mean"].iloc[2], 3), 8, color=ink, ha="right", bold=True)
        a = ax(x + 38, 33, 123, 82)
        a.set(ylim=bounds, yticks=ticks)
        a.grid(axis="y", color=grid, lw=0.65)
        a.axhline(0, color=slate, lw=0.9, zorder=1)
        a.axvspan(1.65, 2.35, color="#DCF2F0" if j == 2 else "#F0F5F7", lw=0, zorder=0)
        for i, (_, t) in enumerate(r.iterrows()):
            c = teal if i == 2 else blue
            a.errorbar(
                i,
                t["mean"],
                yerr=[[t["mean"] - t.lo], [t.hi - t["mean"]]],
                color=c,
                capsize=3.5,
                elinewidth=1.25,
                capthick=1,
                lw=0,
                zorder=3,
            )
            a.scatter(
                i,
                t["mean"],
                s=41 if i == 2 else 29,
                marker="D" if i == 2 else "o",
                color=c,
                edgecolors="white",
                linewidth=0.6,
                zorder=5,
            )
        budget_labels(a)
        a.set_ylabel(f"Δ regret ({unit})", labelpad=1.3)
        if j != 2:
            a.yaxis.set_major_formatter(
                FuncFormatter(lambda v, p: f"{v:.2f}".replace("-", "−") if abs(v) > 1e-9 else "0")
            )


def paired_outcomes():
    # Each assay belongs to exactly one category at every read budget.
    # Hold the row locations fixed between panels d and e.
    hit = (d == 0) & (fixed == 0)
    miss = (d == 0) & (fixed > 0)
    win = d < 0
    loss = d > 0
    assert np.all(hit.astype(int) + miss + win + loss == 1)
    title(3, 157, "d", "PKIS2 outcomes in 406 assays")
    top = 193
    dy = 27
    ys = top + dy * (np.arange(4) + 0.5)
    txt(3, 181, "Reads", 7.8, slate)
    fig.add_artist(
        Rectangle(
            (1 / W, 1 - (ys[2] + dy / 2) / H),
            515 / W,
            dy / H,
            facecolor="#EBF7F6",
            edgecolor="none",
            transform=fig.transFigure,
            zorder=-2,
        )
    )
    for k, y in enumerate(ys):
        txt(14, y, str(budgets[k]), 8.3, color=teal if k == 2 else slate, ha="center", bold=k == 2)
    # Ties are distinguished by whether both policies attain the maximum.
    # The two axes have separate count scales and never link different assays.
    for xx, width, l, r, label, L, R, col1, col2, mx in [
        (42, 105, hit, miss, "Equal regret", "Both hit", "Both miss", blue, "#7993A3", 300),
        (178, 100, win, loss, "Lower regret", "Updated", "Fixed", teal, rust, 90),
    ]:
        txt(xx + width / 2, 171.5, label, 8, ink, ha="center", bold=True)
        key(xx + 1, 183.5, col1, L, "o")
        key(xx + 57, 183.5, col2, R, "s")
        a = ax(xx, top, width, dy * 4)
        a.set_facecolor("none")
        a.set(xlim=(0, mx), ylim=(3.5, -0.5), yticks=[], xticks=np.linspace(0, mx, 4))
        a.set_xlabel("Assays", labelpad=2.1)
        a.spines["left"].set_visible(False)
        a.grid(axis="x", color=grid, lw=0.6)
        for k, (u, v) in enumerate(zip(l.sum(0), r.sum(0))):
            a.plot([u, v], [k, k], lw=1.6, c="#B2C6CF", zorder=1)
            for val, col, marker, sgn in [
                (u, col1, "o", 1 if u > v else -1),
                (v, col2, "s", 1 if v > u else -1),
            ]:
                a.scatter(
                    val,
                    k,
                    s=37,
                    c=col,
                    marker=marker,
                    edgecolors="white",
                    linewidths=0.65,
                    zorder=3,
                )
                txt(
                    xx + width * val / mx + sgn * 5,
                    ys[k],
                    str(val),
                    7.75,
                    ink,
                    ha="left" if sgn > 0 else "right",
                    bold=k == 2,
                )
    title(305, 157, "e", "PKIS2 mean change in regret")
    neg = np.minimum(d, 0).mean(0)
    pos = np.maximum(d, 0).mean(0)
    total = d.mean(0)
    assert np.allclose(neg + pos, total)
    # Two unsigned gross contributions share the same origin and scale.
    # The signed updated-minus-fixed difference is printed separately.
    key(326, 181, teal, "Gain")
    key(384, 181, rust, "Loss")
    txt(495, 181, "Net (pp)", 7.7, ink, ha="center", bold=True)
    a = ax(317, top, 141, 4 * dy)
    a.set_facecolor("none")
    a.set(xlim=(0, 5.8), ylim=(3.5, -0.5), xticks=np.arange(6), yticks=[])
    a.grid(axis="x", color=grid, lw=0.65)
    a.set_xlabel("Contribution (pp)", labelpad=2.1)
    a.spines["left"].set_visible(True)
    for k, y in enumerate(ys):
        for step, mag, col in [(-0.142, -neg[k], teal), (0.142, pos[k], rust)]:
            a.barh(k + step, mag, height=0.218, color=col, linewidth=0)
            txt(317 + 141 * mag / 5.8 + 3, y + step * dy, f"{mag:.3f}", 7.45, ink)
        txt(
            495,
            y,
            signed(total[k], 3),
            8.15,
            color=teal if k == 2 else ink,
            ha="center",
            bold=k == 2,
        )


def individual():
    title(3, 348, "f", "PKIS2 assay differences at eight reads")
    a = ax(35, 375, 251, 84)
    v = np.sort(d[:, 2][d[:, 2] != 0])
    cut = (v < 0).sum()
    txt(18, 362, f"{cut} improved", 7.6, color=teal, bold=True)
    txt(115, 362, f"{n - len(v)} unchanged", 7.6, color=slate)
    txt(281, 362, f"{len(v) - cut} worsened", 7.6, color=rust, bold=True, ha="right")
    a.set(
        ylim=(-85, 70),
        yticks=[-80, -40, 0, 40],
        xlim=(0.35, len(v) + 0.65),
        xticks=[1, 20, 40, 60, 77],
    )
    a.grid(axis="y", color=grid, lw=0.7)
    a.axhline(0, color=slate, lw=0.75)
    a.axvline(cut + 0.5, color=soft, lw=0.75, ls=(0, (2, 2)))
    c = np.where(v < 0, teal, rust)
    a.vlines(np.arange(len(v)) + 1, 0, v, color=c, lw=1.5)
    a.scatter(np.arange(len(v)) + 1, v, c=c, linewidths=0, s=5, zorder=3)
    a.set_ylabel("Δ regret (pp)", labelpad=1)
    a.set_xlabel(f"Rank among the {len(v)} unequal outcomes", labelpad=1.5)
    a.text(6, -67, signed(v.min(), 0), color=teal, ha="left", fontsize=7.5, weight="bold")
    a.text(72, 51, signed(v.max(), 0), color=rust, ha="right", fontsize=7.5, weight="bold")


def alternatives():
    title(305, 348, "g", "PKIS2 policies at eight reads")
    names = [
        "Kernel weights",
        "Fixed empirical",
        "Updated Gaussian",
        "Guarded tree",
        "Unguarded tree",
        "Ranked means",
        "Fixed Gaussian",
    ]
    ids = ["smooth", "greedy", "gauss", "guard", "tree", "mean", "static741"]
    losses = [table[f"{i}_8"].mean() for i in ids]
    hits = [sum(table[f"{i}_8"] == 0) for i in ids]
    assert sorted(losses) == losses
    a = ax(396, 371, 88, 95)
    a.set(
        xlim=(0, 5.06),
        ylim=(6.5, -0.5),
        xticks=[0, 1, 2, 3, 4, 5],
        yticks=np.arange(7),
        yticklabels=names,
    )
    a.tick_params(axis="y", length=0, pad=4, labelsize=7.35)
    a.grid(axis="x", lw=0.65, color=grid)
    a.spines["left"].set_visible(False)
    txt(439, 362, "Mean regret (pp)", size=7.4, ha="center", color=slate)
    txt(501, 362, "Hits", size=7.4, ha="center", color=slate)
    for i, (x, h, c) in enumerate(zip(losses, hits, [violet, blue, teal, soft, soft, soft, blue])):
        a.barh(i, x, color=c, height=0.65)
        a.text(
            x - 0.12,
            i,
            f"{x:.2f}",
            ha="right",
            va="center",
            fontsize=7.1,
            color=ink if c == soft else "white",
            weight="bold",
        )
        a.text(
            1.19,
            i,
            str(h),
            transform=a.get_yaxis_transform(),
            ha="center",
            va="center",
            fontsize=7.5,
            color=ink,
        )
        if i in (2, 6):
            a.get_yticklabels()[i].set_color(c)
            a.get_yticklabels()[i].set_fontweight("bold")


intervals()
paired_outcomes()
individual()
alternatives()

finish(fig, "FigS4", FONT_SCALE)
