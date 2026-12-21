"""Fig3. Miss frequency and miss size. See Data_Map.csv for source files."""

from _render import get_inputs, finish
import numpy as np
import pandas as pd
import json
import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle

INPUTS = get_inputs("Fig3")
ACCENT = "#007B7C"
FONT_SCALE = 1.0


V = INPUTS / "initial/Validation"
q = pd.read_csv(V / "results/group.csv")
order = "Papp Efflux KSOL HLM MLM BioSOL BioHLM BioER".split()
labels = ["Papp", "Efflux", "KSOL", "HLM", "MLM", "Solubility", "HLM", "Efflux"]
p, e = [
    json.loads((V / "inputs" / (k + ".json")).read_text(encoding="utf-8"))["targets"]
    for k in order[:2]
]
assert len(p) == len(e) == 74 and sum(map(lambda x: len(x["ids"]), p)) == 337
assert all(
    sorted(zip(i["keys"], i["ids"])) == sorted(zip(j["keys"], j["ids"])) for i, j in zip(p, e)
)
a = []
obs = {}
outcomes = {}
for k in order:
    g = q[(q.id == k) & (q.policy.isin(["mean", "whole"]))]
    assert (g.w == 1).all()
    t = g.pivot(index="group", columns="policy", values="regret")
    h = t["mean"].values
    b = t.whole.values
    assert np.array_equal(t.index, np.arange(1, len(t) + 1)) and np.isfinite(h + b).all()
    m, n = (h > 0).mean(), (b > 0).mean()
    x, y = h[h > 0].mean(), b[b > 0].mean()
    u = (m - n) * (x + y) / 2
    v = (x - y) * (m + n) / 2
    w = h.mean() - b.mean()
    assert abs(u + v - w) < 1e-12 and abs(w - m * x + n * y) < 1e-12
    a.append(
        [
            k,
            len(t),
            sum(h > 0),
            sum(b > 0),
            x,
            y,
            u,
            v,
            w,
            *[z / b.mean() * 100 for z in (u, v, w)],
        ]
    )
    obs[k] = (h, b)
    outcomes[k] = (h == 0).astype(int) - (b == 0).astype(int)
f = pd.DataFrame(
    a,
    columns="endpoint G misses_f misses_w mean_miss_f mean_miss_w frequency size net frequency_pct size_pct net_pct".split(),
)
ab = pd.DataFrame(
    {
        "group": range(1, 75),
        "size": [len(i["ids"]) for i in p],
        "same_ranking": [int(i["ids"] == j["ids"]) for i, j in zip(p, e)],
    }
)
for k in order[:2]:
    ab[k + "_Flexible"], ab[k + "_Whole"] = obs[k]
    ab[k + "_change"] = outcomes[k]
assert (
    ab.same_ranking.sum() == 20
    and ((outcomes["Papp"] != 0) & (outcomes["Efflux"] != 0)).sum() == 1
)
ink = "#14344A"
teal = ACCENT
blue = "#346BA1"
aqua = "#65BDCA"
burnt = "#C25C32"
violet = "#785D9C"
muted = "#426077"
grid = "#D5E4E8"
dim = "#ABBFC9"
mpl.rcParams.update(
    {
        "pdf.fonttype": 42,
        "font.family": "DejaVu Sans",
        "text.color": ink,
        "font.size": 8.1,
        "axes.edgecolor": dim,
        "xtick.color": muted,
        "ytick.color": muted,
        "axes.labelcolor": ink,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.spines.left": False,
        "xtick.major.size": 2.4,
        "ytick.major.size": 0,
        "axes.linewidth": 0.65,
        "axes.axisbelow": True,
    }
)
W, H = 525, 415
fig = plt.figure(figsize=(W / 72, H / 72), facecolor="white")


def text(x, y, t, col=ink, sz=8, b=False, ha="left"):
    fig.text(
        x / W,
        1 - y / H,
        t,
        fontsize=sz,
        color=col,
        fontweight="bold" if b else "normal",
        va="center",
        ha=ha,
    )


def box(x, y, w, h, c):
    fig.add_artist(
        Rectangle((x / W, 1 - (y + h) / H), w / W, h / H, facecolor=c, edgecolor="none", zorder=-3)
    )


def head(x, y, l, t):
    text(x, y, l, ink, 12, True)
    text(x + 16, y, t, ink, 9.65, True)


def ax(x, y, w, h):
    return fig.add_axes([x / W, 1 - (y + h) / H, w / W, h / H])


head(0, 8, "a", "Two endpoints on the same 74 scaffolds")
for x, c, t in [
    (78, teal, "Both hit"),
    (150, blue, "Flexible only"),
    (240, burnt, "Whole only"),
    (329, "#D9E4E9", "Neither hits"),
]:
    box(x, 23, 8, 8, c)
    text(x + 12, 27, t, muted, 7.85)
text(456, 27, "Hits  F / W", muted, 7.7, True)
# Sort by membership size, then by the original group number. Do not sort by outcome.
idx = np.argsort(ab["size"].values, kind="stable")
for j, k in enumerate(order[:2]):
    y = 38 + 17 * j
    h, b = obs[k]
    text(0, y + 6, "Papp" if not j else "Efflux", ink, 8.5, True)
    for col, i in enumerate(idx):
        c = teal if h[i] == b[i] == 0 else blue if h[i] == 0 else burnt if b[i] == 0 else "#D9E4E9"
        box(78 + col * 4.91, y, 4.19, 12, c)
    text(479, y + 6, f"{sum(h == 0)} / {sum(b == 0)}", ink, 8.5, True, "center")
text(259, 78, "One column per scaffold, ordered by group size", muted, 7.9, False, "center")
box(0, 89, 525, 0.55, grid)
for j, k in enumerate(order[:2]):
    x = j * 267
    head(x, 103, "bc"[j], ("Papp" if j == 0 else "Efflux") + " among misses")
    aa = ax(x + 51, 126, 152, 51)
    ma = max(max(z) for z in obs[k])
    aa.set_xlim(0, ma * 1.065)
    aa.set_ylim(-0.59, 1.59)
    aa.set_yticks([1, 0], ["Whole", "Flexible"])
    aa.xaxis.set_major_locator(mpl.ticker.MaxNLocator(nbins=4))
    aa.grid(axis="x", color=grid, lw=0.55)
    aa.tick_params(labelsize=7.6)
    aa.set_xlabel("Regret (asinh units)", fontsize=7.65, labelpad=2)
    text(x + 230, 117, "n  /  Mean", muted, 7.3, True, "center")
    for off, z, c in [(1, obs[k][1], burnt), (0, obs[k][0], teal)]:
        z = np.sort(z[z > 0])
        xs = []
        ys = []
        # In display points use the closest unoccupied vertical position.
        # Preserve every horizontal coordinate on the common endpoint scale.
        d = 3.3
        for xi in z:
            a = xi / ma * 152 / 1.065
            opts = [0.0]
            for x0, y0 in zip(xs, ys):
                if abs(x0 - a) < d:
                    shift = np.sqrt(d * d - (a - x0) ** 2)
                    opts.extend((y0 + shift, y0 - shift))
            y = next(
                u
                for u in sorted(opts, key=abs)
                if all((a - x0) ** 2 + (u - y0) ** 2 >= d * d - 1e-7 for x0, y0 in zip(xs, ys))
            )
            xs.append(a)
            ys.append(y)
        assert max(map(abs, ys)) + d / 2 < 0.5 * 51 / 2.18
        aa.scatter(z, off + np.asarray(ys) * 2.18 / 51, s=10, c=c, lw=0.3, ec="white", zorder=3)
        aa.plot([z.mean()] * 2, [off - 0.38, off + 0.38], color=ink, lw=1.15, zorder=4)
        text(
            x + 230,
            126 + (1.59 - off) * 51 / 2.18,
            f"{len(z)} / {z.mean():.3f}",
            ink,
            7.4,
            False,
            "center",
        )
box(0, 212, 525, 0.55, grid)
head(0, 227, "d", "Change in mean regret relative to Whole")
for x, t in [(133, "Miss frequency"), (273, "Size of misses"), (412, "Net change")]:
    text(x + 54, 245, t, muted, 8.05, True, "center")
text(0, 245, "Source", muted, 8.05, True)
text(61, 245, "Endpoint", muted, 8.05, True)
for j, k in enumerate(order):
    y = 255 + (j + 0.5) * 16
    if j == 0:
        box(0, y - 7.7, 524, 15.4, "#ECF7F6")
    if j == 5:
        box(0, y - 8.3, 524, 0.6, grid)
    if j in (0, 5):
        text(0, y, "ExpansionRx" if not j else "Biogen", teal if not j else violet, 7.35, True)
    text(61, y, labels[j], teal if j < 5 else violet, 7.75, not j)
for j, key in enumerate(["frequency_pct", "size_pct", "net_pct"]):
    left = [133, 273, 412][j]
    aa = ax(left, 255, 84, 128)
    aa.set_ylim(7.5, -0.5)
    aa.set_yticks([])
    aa.set_xlim(-60, 70)
    aa.set_xticks([-60, 0, 60])
    aa.tick_params(labelsize=7.1)
    aa.axvline(0, c="#95B3BB", lw=0.78)
    aa.grid(axis="x", color=grid, lw=0.5)
    aa.patch.set_alpha(0)
    for i, z in enumerate(f[key].values):
        co = teal if z < 0 else burnt if z > 0 else muted
        aa.plot([0, z], [i, i], color=co, alpha=0.62, lw=2.2, solid_capstyle="butt")
        aa.scatter(
            z,
            i,
            c=co,
            s=18 if j != 2 else 22,
            marker="o" if j != 2 else "D",
            lw=0.45,
            ec="white",
            zorder=5,
        )
        text(
            left + 111,
            255 + (i + 0.5) * 16,
            ("0.0" if z == 0 else f"{z:+.1f}").replace("-", "−"),
            co,
            7.7,
            j == 2,
            "right",
        )
text(319, 408, "Contribution (% of Whole mean regret)", muted, 8.1, False, "center")

finish(fig, "Fig3", FONT_SCALE)
