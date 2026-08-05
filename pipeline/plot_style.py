"""Publication-style matplotlib / seaborn defaults."""

from __future__ import annotations

import matplotlib as mpl
import matplotlib.pyplot as plt
import seaborn as sns

_WHITE_FACE = "#FFFFFF"
_WHITE_RC = {
    "figure.facecolor": _WHITE_FACE,
    "axes.facecolor": _WHITE_FACE,
    "savefig.facecolor": _WHITE_FACE,
    "savefig.transparent": False,
    "font.family": "serif",
    "font.serif": ["Times New Roman", "Times", "DejaVu Serif"],
    "mathtext.fontset": "stix",
    "text.color": "#111827",
    "axes.labelcolor": "#111827",
    "axes.titlecolor": "#111827",
    "xtick.color": "#374151",
    "ytick.color": "#374151",
    "axes.edgecolor": "#9CA3AF",
    "grid.color": "#D1D5DB",
    "grid.alpha": 0.5,
    "legend.edgecolor": "#9CA3AF",
    "legend.facecolor": _WHITE_FACE,
}


def apply_white_figure(fig=None):
    fig = fig or plt.gcf()
    fig.patch.set_facecolor(_WHITE_FACE)
    fig.patch.set_alpha(1.0)
    for ax in fig.axes:
        ax.set_facecolor(_WHITE_FACE)
        ax.patch.set_alpha(1.0)
    return fig


def use_white_plots(context: str = "notebook", style: str = "ticks", font_scale=None) -> None:
    if font_scale is not None:
        sns.set_theme(style=style, context=context, font_scale=font_scale)
    else:
        sns.set(style=style, context=context)
    mpl.rcParams.update(_WHITE_RC)
    try:
        from IPython import get_ipython

        ip = get_ipython()
        if ip is not None:
            ip.run_line_magic(
                "config",
                "InlineBackend.rc = {'figure.facecolor': 'white', 'axes.facecolor': 'white'}",
            )
            ip.run_line_magic(
                "config",
                "InlineBackend.print_figure_kwargs = {'bbox_inches': 'tight'}",
            )
    except Exception:
        pass


# Notebook aliases used throughout the analysis cells.
apply_transparent_figure = apply_white_figure
use_transparent_plots = use_white_plots
