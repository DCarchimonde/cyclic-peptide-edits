"""Fig7. Reallocation and calibration. See Data_Map.csv for source files."""

from _render import get_inputs, finish
import matplotlib.pyplot as plt
import csv

INPUTS = get_inputs("Fig7")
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


lab = ["Earlier 68", "Inclusive 121", "Strict 118"]
f = plt.figure(figsize=(8.45, 3.05))
a = f.add_axes([0.152, 0.225, 0.32, 0.593])
b = f.add_axes([0.613, 0.225, 0.358, 0.593])
for x, base, c, title in [
    (a, "two", "a", "Versus Top two"),
    (b, "guard", "b", "Versus uncalibrated"),
]:
    tag(x, c, title)
    style(x)
    x.axvline(0, color=grey, lw=0.9)
    for i, path in enumerate(
        ["m14/intervals.csv", "m14/extra/intervals.csv", "m14/extra/strict/intervals.csv"]
    ):
        [r] = [
            r
            for r in read(path)
            if r["panel"] in ["PappExtra", "ExternalPapp"]
            and r["A"] == "new"
            and r["B"] == base
            and r["metric"] == "least_gain"
            and r.get("method", "replanned") == "replanned"
        ]
        vals = [float(r[k]) for k in ["estimate", "low", "high"]]
        m, l, h = vals
        co = [teal, grey, navy][i]
        x.errorbar(
            [m],
            [2 - i],
            xerr=[[m - l], [h - m]],
            fmt="o",
            ms=6,
            capsize=3,
            lw=1.45,
            color=co,
            mec="white",
            mew=0.8,
        )
        x.text(
            m,
            2 - i + 0.17,
            f"{m:+.3f}".replace("-", "−"),
            ha="center",
            color=co,
            fontsize=9.2,
            fontweight="bold",
        )
    x.set(
        xlim=(-0.255, 0.207),
        ylim=(-0.38, 2.56),
        yticks=[2, 1, 0],
        yticklabels=lab,
        xticks=[-0.2, -0.1, 0, 0.1, 0.2],
        xlabel="Least gain after reallocation",
    )
    x.tick_params(axis="y", length=0)

finish(f, "Fig7", FONT_SCALE)
