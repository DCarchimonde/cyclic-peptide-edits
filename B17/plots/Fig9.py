"""Fig9. Comparison of ten batch criteria. See Data_Map.csv for source files."""

from _render import get_inputs, finish
import matplotlib.pyplot as plt
import csv

INPUTS = get_inputs("Fig9")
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
f = plt.figure(figsize=(8.45, 3.92))
methods = ["new", "two", "guard", "qPO", "best", "qKG", "GIBBON", "VTL", "qEI", "logdet"]
labels = [
    "Calibrated",
    "Top two",
    "Uncalibrated",
    "qPO",
    "Best score",
    "qKG",
    "GIBBON",
    "Contrast VTL",
    "qEI proxy",
    "Log det",
]
for i, (val, title, xlabel, lims) in enumerate(
    [
        ("regret", "Mean regret", "Transformed units", (0.235, 0.355)),
        ("hits", "Exact hits", "Groups out of 118", (58, 92)),
    ]
):
    a = f.add_axes([0.168 + 0.448 * i, 0.17, 0.339, 0.691])
    style(a)
    tag(a, "ab"[i], title)
    a.set(xlim=lims, ylim=(9.55, -0.65), xlabel=xlabel)
    for j, m in enumerate(methods):
        v = float(pol["PappStrict", m][val])
        co = navy if m == "new" else (teal if m == ["GIBBON", "VTL"][i] else grey)
        a.hlines(j, lims[0], v, lw=1.6, color=co, alpha=0.42)
        a.scatter(v, j, c=co, s=38 if m in ("new", "GIBBON", "VTL") else 23, zorder=3)
        a.text(
            v + 0.0038 if i == 0 else v + 1.0,
            j,
            f"{v:.3f}" if i == 0 else f"{v:.0f}",
            fontsize=8.55,
            color=co,
            va="center",
            fontweight="bold" if co != grey else "normal",
        )
    if i == 0:
        a.set_yticks(range(10), labels)
        a.set_xticks([0.24, 0.27, 0.30, 0.33])
    else:
        a.set_yticks([])
    a.tick_params(axis="y", length=0)

finish(f, "Fig9", FONT_SCALE)
