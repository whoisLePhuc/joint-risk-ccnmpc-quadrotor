"""One style for all figures. Every colour has one meaning in the paper; ../tex/style.tex holds the same values for the diagrams."""
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

ACCENT = "#1f5fbf"      # the proposed controller: vehicle, path, key blocks
OTHER = "#d9541e"       # what it is compared with: baseline, no commitment
MOVING = "#12a594"      # moving obstacles
FIXED = "#7b8087"       # fixed obstacles
INK, INK2, GRID = "#1d1d1f", "#63666a", "#e3e5e8"      # text and targets, secondary text and axes, grid
WASH = "#eef3fa"        # light background that marks the proposed controller
SIZE, SMALL = 8, 7

plt.rcParams.update({"font.family": "serif", "font.serif": ["Times New Roman", "DejaVu Serif"], "mathtext.fontset": "stix", "font.size": SIZE, "axes.titlesize": SIZE, "axes.labelsize": SIZE,
                     "axes.edgecolor": INK2, "axes.linewidth": 0.5, "axes.labelcolor": INK, "text.color": INK, "xtick.color": INK2, "ytick.color": INK2, "xtick.labelcolor": INK, "ytick.labelcolor": INK,
                     "xtick.labelsize": SMALL, "ytick.labelsize": SMALL, "xtick.major.size": 2, "ytick.major.size": 2, "xtick.major.width": 0.5, "ytick.major.width": 0.5,
                     "axes.spines.top": False, "axes.spines.right": False, "axes.grid": True, "axes.grid.axis": "x", "grid.color": GRID, "grid.linewidth": 0.5, "axes.axisbelow": True,
                     "pdf.fonttype": 42, "legend.frameon": False, "legend.fontsize": SMALL})


def rgba(c, a=1.0):
    return (*matplotlib.colors.to_rgb(c), a)
