"""Shared map presentation, separate from scientific bathymetry operators."""

import cmocean
from matplotlib.colors import Normalize

from .config import load_config


def bathymetry_style():
    settings = load_config("map_style")["bathymetry"]
    return {
        "cmap": getattr(cmocean.cm, settings["colormap"]),
        "norm": Normalize(settings["minimum_m"], settings["maximum_m"]),
    }


def style_depth_colorbar(colorbar):
    """Use the same values and shallow-at-top orientation on both maps."""
    settings = load_config("map_style")["bathymetry"]
    colorbar.set_label(settings["label"])
    colorbar.set_ticks(settings["ticks_m"])
    if not colorbar.ax.yaxis_inverted():
        colorbar.ax.invert_yaxis()


def map_land_color():
    return load_config("map_style")["bathymetry"]["land_color"]
