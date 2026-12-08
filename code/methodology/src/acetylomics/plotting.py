"""Shared publication figure policy: real Times New Roman, editable PDF/SVG."""
from pathlib import Path
import os
import matplotlib as mpl
from matplotlib import font_manager
from matplotlib.colors import LinearSegmentedColormap

SOFT_PALETTE = ["#6F93AA", "#C58D88", "#87A58D", "#A391B3", "#BEA16F", "#77A39E", "#99A9BC", "#C1A893", "#A6B878", "#B593A4", "#849DAD", "#B6AE98"]
SOFT_SEQUENTIAL = LinearSegmentedColormap.from_list("bcmc_soft_blue", ["#F5F5F2", "#B8D0D3", "#648A9E"])


def apply_style():
    # Explicit registration avoids silent substitution on machines with stale caches.
    if os.name == "nt":
        for filename in ("times.ttf", "timesbd.ttf", "timesi.ttf", "timesbi.ttf"):
            path=Path(os.environ.get("WINDIR",r"C:\Windows"))/"Fonts"/filename
            if path.exists():font_manager.fontManager.addfont(str(path))
    font_manager.findfont(font_manager.FontProperties(family="Times New Roman"),fallback_to_default=False)
    mpl.rcParams.update({
        "font.family":"Times New Roman", "font.serif":["Times New Roman"], "font.size":10,
        "axes.titlesize":11, "axes.labelsize":10, "xtick.labelsize":9, "ytick.labelsize":9,
        "legend.fontsize":9, "axes.prop_cycle":mpl.cycler(color=SOFT_PALETTE),
        "axes.spines.top":False, "axes.spines.right":False,
        "axes.edgecolor":"#62686A", "axes.labelcolor":"#30383B", "text.color":"#30383B",
        "xtick.color":"#50595D", "ytick.color":"#50595D", "grid.color":"#DFE5E7",
        "axes.facecolor":"white", "figure.facecolor":"white", "savefig.facecolor":"white",
        "pdf.fonttype":42, "ps.fonttype":42, "svg.fonttype":"none",
        "mathtext.fontset":"stix", "axes.unicode_minus":False,
    })


def save_figure(figure,path,dpi=190):
    """Save three matching formats; SVG keeps text, PDF embeds TrueType fonts."""
    path=Path(path);path.parent.mkdir(parents=True,exist_ok=True)
    # Matplotlib automatically rasterizes long colorbars. Keep all generated
    # chart artists vector; genuine H&E AxesImage backgrounds remain images.
    for artist in figure.findobj():
        if hasattr(artist,"get_rasterized") and artist.get_rasterized():artist.set_rasterized(False)
    for suffix in (".png",".pdf",".svg"):
        figure.savefig(path.with_suffix(suffix),dpi=dpi,bbox_inches="tight")
