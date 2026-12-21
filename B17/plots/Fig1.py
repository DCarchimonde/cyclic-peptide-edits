"""Fig1. Four analogues, joint misses and coverage. See Data_Map.csv for source files."""

from _render import get_inputs, finish
import json
import csv
import numpy as np
from rdkit import Chem
from rdkit.Chem import rdDepictor
from rdkit.Chem.Draw import rdMolDraw2D
from fontTools.pens.basePen import BasePen
from fontTools.svgLib.path import parse_path
import xml.etree.ElementTree as xt
import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.path import Path as MPath
from matplotlib.patches import PathPatch

INPUTS = get_inputs("Fig1")
ACCENT = "#007b7b"
FONT_SCALE = 1.0


B = INPUTS / "initial"
E = INPUTS / "extension/E17"


def read(f):
    with f.open(encoding="utf-8-sig", newline="") as h:
        return list(csv.DictReader(h))


def get(f):
    return json.loads(f.read_bytes())


ink, teal, gray, rust, light, blue, violet, sky = (
    "#12374d",
    ACCENT,
    "#466477",
    "#be542e",
    "#d1e3e8",
    "#325f9d",
    "#755697",
    "#9cdad6",
)
mpl.rcParams.update(
    {
        "pdf.fonttype": 42,
        "font.family": "DejaVu Sans",
        "font.size": 9,
        "xtick.color": gray,
        "ytick.color": gray,
        "axes.labelcolor": gray,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.edgecolor": light,
        "text.color": ink,
        "axes.linewidth": 0.8,
        "xtick.major.size": 2,
        "ytick.major.size": 2,
        "legend.frameon": False,
    }
)


class ShapePen(BasePen):
    """Use exact lines and quadratic curves from the RDKit SVG as PDF paths."""

    def __init__(self):
        super().__init__(None)
        self.verts = []
        self.cmd = []

    def _moveTo(self, p):
        self.start = p
        self.verts.append(p)
        self.cmd.append(MPath.MOVETO)

    def _lineTo(self, p):
        self.verts.append(p)
        self.cmd.append(MPath.LINETO)

    def _curveToOne(self, *pts):
        self.verts.extend(pts)
        self.cmd.extend([MPath.CURVE4] * 3)

    def _qCurveToOne(self, *pts):
        self.verts.extend(pts)
        self.cmd.extend([MPath.CURVE3] * 2)

    def _closePath(self):
        self.verts.append(self.start)
        self.cmd.append(MPath.CLOSEPOLY)


def head(x, y, l, s):
    f.text(x, y, l, color=teal, fontsize=12.7, weight="bold", va="center")
    f.text(x + 0.033, y, s, fontsize=10.1, weight="bold", va="center")


def txt(x, y, s, c=ink, size=9, b=False, ha="center"):
    f.text(x, y, s, ha=ha, va="center", fontsize=size, color=c, weight="bold" if b else "normal")


g = 38
d = get(E / "strict/input/PappExtra.json")["targets"][g - 1]
facts = {
    int(r["activity_id"]): float(r["standard_value"])
    for r in get(E / "m15/transfer/outcomes.json")["activities"]
}
roster = {
    int(r["activity_id"]): r for r in read(E / "strict/final_roster.csv") if int(r["group"]) == g
}
order = d["ids"]
y = np.array([facts[i] * float(roster[i]["multiplier"]) for i in order])
assert np.allclose(y, [0.89, 7.3, 5.4, 27])
assert all(roster[i]["assay"] == "CHEMBL3815755" for i in order)
plan = get(E / "strict/plans/PappExtra.json")["plans"]
assert [plan[p][0]["sets"][g - 1] for p in ("whole", "mean")] == [[], [0, 1]]
mols = [Chem.MolFromSmiles(roster[i]["smiles"]) for i in order]
template = Chem.MolFromSmiles(roster[order[0]]["core"])
rdDepictor.Compute2DCoords(template)
for mol in mols:
    rdDepictor.GenerateDepictionMatching2DStructure(mol, template)


def molecule(ax, mol):
    svg = rdMolDraw2D.MolDraw2DSVG(480, 305)
    opts = svg.drawOptions()
    opts.useBWAtomPalette()
    opts.bondLineWidth = 2.7
    opts.padding = 0.024
    opts.fixedBondLength = 35
    opts.minFontSize = 19
    svg.DrawMolecule(mol)
    svg.FinishDrawing()
    for el in xt.fromstring(svg.GetDrawingText()).iter():
        if not el.tag.endswith("path"):
            continue
        pen = ShapePen()
        parse_path(el.attrib["d"], pen)
        pat = MPath(pen.verts, pen.cmd)
        atom = el.attrib.get("class", "").startswith("atom-") or "fill-rule" not in el.attrib.get(
            "style", ""
        )
        ax.add_patch(
            PathPatch(
                pat,
                facecolor=teal if atom else "none",
                edgecolor="none" if atom else ink,
                lw=0.82,
                joinstyle="round",
                capstyle="round",
            )
        )
    ax.set(xlim=[0, 480], ylim=[305, 0], aspect="equal")
    ax.set_axis_off()


pairs = []
for pp in ["Wang", "ExpansionRx", "Earlier 68", "Strict 118"]:
    if pp == "Wang":
        rows = [
            r
            for r in read(B / "data/f7/paired.csv")
            if r["src"] == "caco" and r["A"] == "flex" and r["B"] == "whole"
        ]
        a, b = [np.array([float(r["regret_" + q]) for r in rows]) for q in ("A", "B")]
    elif pp == "ExpansionRx":
        rows = read(B / "Diagnostics/replay/Papp_pairs.csv")
        a, b = [np.array([float(r[q + "_regret"]) for r in rows]) for q in ("flexible", "whole")]
    else:
        s = read(
            E
            / (
                "bridge/losses/ExternalPapp.csv"
                if pp == "Earlier 68"
                else "strict/losses/PappExtra.csv"
            )
        )
        a, b = [
            np.array([float(r["regret"]) for r in s if r["policy"] == q])
            for q in ("mean", "whole")
        ]
    assert a.mean() < b.mean() and (a == 0).sum() < (b == 0).sum()
    assert np.all(a[(a * b) > 0] <= b[(a * b) > 0] + 1e-10)
    pairs.append((pp, a, b))
assert (len(a), int((a == 0).sum()), int((b == 0).sum())) == (118, 76, 80)
assert np.allclose([a[g - 1], b[g - 1]], np.arcsinh(y[-1]) - np.arcsinh(y[[1, 0]]))
u = (a == 0) & (b > 0)
v = (a > 0) & (b == 0)
w = (b > a) & (a > 0)
assert list(np.nonzero(w)[0] + 1) == [38, 44, 62, 79]
f = plt.figure(figsize=(8.6, 7.8))
head(0.005, 0.977, "a", "Four analogues in forecast order")
txt(0.985, 0.977, "Caco-2  ·  group 38", gray, 9, False, "right")
for i, m in enumerate(mols):
    x = 0.129 + 0.247 * i
    molecule(f.add_axes([x - 0.119, 0.77, 0.238, 0.152]), m)
    txt(x, 0.939, str(i + 1) + "    " + roster[order[i]]["molecule"], gray, 8.1, True)
    col = [rust, teal, gray, ink][i]
    txt(x, 0.745, f"{y[i]:g}", col, 12.2, True)
    txt(
        x,
        0.716,
        ["Whole default", "Flexible choice", "Untested", "Recorded maximum"][i],
        col,
        8.6,
        i != 2,
    )
head(0.005, 0.656, "b", "Where the two lists differ in the strict set")
ax = f.add_axes([0.080, 0.431, 0.875, 0.17])
start = 0
for j, (mask, col, label) in enumerate(
    [(u, teal, "Flexible alone hits"), (v, rust, "Whole alone hits"), (w, violet, "Both miss")]
):
    inds = np.where(mask)[0]
    inds = inds[np.argsort(-abs(b[inds] - a[inds]))]
    xs = np.arange(len(inds)) + start
    vals = b[inds] - a[inds]
    ax.bar(xs, vals, color=col, width=0.76)
    ax.text(xs.mean(), 3.1, label, ha="center", color=col, weight="bold", fontsize=8.8)
    ax.text(
        xs.mean(),
        -3.20,
        "Total  " + f"{vals.sum():+.3f}".replace("-", "−"),
        ha="center",
        va="center",
        color=col,
        weight="bold",
        fontsize=9,
    )
    if j < 2:
        ax.axvline(xs[-1] + 1, color=light, lw=0.8)
    if j == 2:
        for x, k, amt in zip(xs, inds, vals):
            ax.text(x, amt + 0.16, str(k + 1), fontsize=8.25, ha="center", color=violet)
    start = xs[-1] + 2
ax.set(
    xlim=(-0.9, xs[-1] + 0.9),
    ylim=(-3.6, 3.74),
    yticks=[-2, 0, 2],
    xticks=[],
    ylabel="Regret saved",
)
ax.axhline(0, color=gray, lw=0.72)
ax.spines["bottom"].set_visible(False)
head(0.005, 0.372, "c", "How many more groups fall within tolerance?")
txt(0.982, 0.372, "Flexible minus Whole", gray, 8.8, False, "right")
for j, (lab, a, b) in enumerate(pairs):
    t = np.unique(np.r_[0, a, b])
    val = (a[:, None] <= t).sum(0) - (b[:, None] <= t).sum(0)
    assert np.isclose(val[:-1] @ np.diff(t), (b - a).sum())
    ax = f.add_axes([0.058 + 0.239 * j, 0.128, 0.204, 0.16])
    ax.set_axisbelow(True)
    ax.axhline(0, color=gray, lw=0.65)
    ax.fill_between(t, np.minimum(val, 0), 0, step="post", color="#f6ccba")
    ax.fill_between(t, np.maximum(val, 0), 0, step="post", color=sky)
    ax.step(t, val, where="post", lw=1.16, color=ink)
    ax.plot([0], [val[0]], "o", ms=4, color=rust, clip_on=False)
    ax.set_xlim(0, t[-1] * 1.01)
    ax.set_ylim(min(-5, val.min() - 0.6), max(5, val.max() + 0.65))
    ax.set_xlabel(
        "Tolerance  (log)" if not j else "Tolerance  (asinh)", fontsize=8.4, labelpad=3.4
    )
    ax.set_title(
        lab if j >= 2 else lab + "  " + str(len(a)),
        fontsize=9.25,
        weight="bold",
        loc="center",
        color=ink,
        pad=5,
    )
    ax.tick_params(labelsize=8)
    ax.yaxis.set_major_locator(mpl.ticker.MaxNLocator(nbins=4, integer=True, symmetric=True))
    ax.xaxis.set_major_locator(mpl.ticker.MaxNLocator(nbins=3))
    txt(0.16 + 0.239 * j, 0.029, f"{(a == 0).sum()} vs {(b == 0).sum()} hits", gray, 8.5, True)

finish(f, "Fig1", FONT_SCALE)
