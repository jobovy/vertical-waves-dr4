"""Plot style."""
import os

import matplotlib

from . import config


def setup():
    os.makedirs(config.FIGDIR, exist_ok=True)
    os.makedirs(config.RESDIR, exist_ok=True)
    matplotlib.rcParams.update({
        "figure.dpi": 110, "savefig.dpi": 130, "savefig.bbox": "tight", "font.size": 11,
        "axes.labelsize": 12, "axes.titlesize": 11, "xtick.direction": "in", "ytick.direction": "in",
        "xtick.top": True, "ytick.right": True, "legend.fontsize": 9,
    })
