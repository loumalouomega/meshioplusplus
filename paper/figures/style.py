"""What the plots of the paper share: the palette of the documentation's diagrams,
type sizes that match the text, and the results they read."""

import csv
import pathlib
import sys

import matplotlib

matplotlib.use("pdf")
import matplotlib.pyplot as plt  # noqa: E402

HERE = pathlib.Path(__file__).resolve().parent
RESULTS = HERE.parent / "experiments" / "results"
sys.path.insert(0, str(HERE.parents[1] / "doc" / "diagrams"))
from diaglib import palette  # noqa: E402

WIDTH = 6.3  # the text block, in inches

# A library keeps its colour and its marker in every plot. The colours were checked
# for colour-blind readers, all pairs, on white; the markers carry them in greyscale.
LIBRARIES = {
    "meshio++": (palette.CORE, "o"),
    "meshio": (palette.PYTHON, "s"),
    "PyVista/VTK": (palette.FORMATS, "D"),
    "trimesh": (palette.CABI, "^"),
}

plt.rcParams.update(
    {
        "font.size": 8,
        "font.family": "sans-serif",
        "pdf.fonttype": 42,
        "axes.edgecolor": palette.MUTED,
        "axes.linewidth": 0.6,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.titlesize": 9,
        "axes.titlelocation": "left",
        "axes.grid.axis": "x",
        "axes.axisbelow": True,
        "grid.color": palette.HAIRLINE,
        "grid.linewidth": 0.6,
        "text.color": palette.INK,
        "axes.labelcolor": palette.INK_2,
        "xtick.color": palette.INK_2,
        "ytick.color": palette.INK_2,
        "legend.frameon": False,
    }
)


def rows(name):
    """The rows of ``<name>.csv`` of the tier the text quotes."""
    tier = "M" if (RESULTS / "M" / "scaling.csv").exists() else "S"
    with open(RESULTS / tier / f"{name}.csv", encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle))


def save(figure, name):
    """Write the PDF without a date, so that a rebuild gives the same file."""
    figure.savefig(HERE / f"{name}.pdf", metadata={"CreationDate": None})
