"""Render each figure to PDF and to two RGB images at 600 dpi."""

from pathlib import Path
import os
import tempfile

from _inputs import get_inputs as get_inputs

if not __debug__:
    raise RuntimeError("Please run without -O so data checks remain active.")
os.environ["MPLBACKEND"] = "Agg"
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.text import Text
import pymupdf
from PIL import Image

OUTPUT = Path(__file__).resolve().parent / "output"
DPI = 600
FORMATS = ("pdf", "tif", "jpg")


def finish(figure, name, font_scale):
    """One Matplotlib render, with two raster versions from the same PDF page."""
    if font_scale != 1:
        if not 0 < font_scale < 5:
            raise ValueError("Check FONT_SCALE.")
        figure.canvas.draw()
        for label in figure.findobj(Text):
            label.set_fontsize(label.get_fontsize() * font_scale)
    OUTPUT.mkdir(exist_ok=True, parents=True)
    with tempfile.TemporaryDirectory(prefix=name + "_", dir=OUTPUT) as tmp:
        root = Path(tmp)
        pdf = root / (name + ".pdf")
        figure.savefig(
            pdf,
            metadata={
                "Title": name,
                "Creator": "Matplotlib",
                "CreationDate": None,
                "ModDate": None,
            },
        )
        plt.close(figure)
        with pymupdf.open(pdf) as doc:
            if len(doc) != 1:
                raise RuntimeError("Expected one page.")
            px = doc[0].get_pixmap(dpi=DPI, colorspace=pymupdf.csRGB, alpha=False)
            im = Image.frombytes("RGB", (px.width, px.height), px.samples)
            del px
        with im:
            im.save(pdf.with_suffix(".tif"), compression="tiff_lzw", dpi=(DPI, DPI))
            im.save(pdf.with_suffix(".jpg"), quality=96, subsampling=0, dpi=(DPI, DPI))
        for ext in FORMATS:
            path = pdf.with_suffix("." + ext)
            os.replace(path, OUTPUT / path.name)
    print(f"{name}: PDF / TIFF / JPG -> {OUTPUT}", flush=True)
