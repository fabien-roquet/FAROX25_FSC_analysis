"""Standalone FAROX25 analysis stage."""

from farox25_analysis.config import load_config
from farox25_analysis.metrics import unidirectionality
from farox25_analysis.paths import data_path, ensure_artifact_dirs, figure_path
from farox25_analysis.plotting import save_all_figures
from farox25_analysis.sections import SECTION_IDS, reach_label, section_label, section_labels
from farox25_analysis.tables import save_table
OBSERVATION_CONFIG = load_config("observations")
VELOCITY_UNCERTAINTY_MS = OBSERVATION_CONFIG["analysis"]["velocity_uncertainty_m_s"]
ensure_artifact_dirs()

import os
import numpy as np
import pandas as pd
import scipy.io
import xarray as xr
import matplotlib.pyplot as plt
import gsw  # TEOS-10

from matplotlib.ticker import FixedLocator, MaxNLocator, FormatStrFormatter
import matplotlib.ticker as mticker
from matplotlib.ticker import FixedLocator, MaxNLocator, FormatStrFormatter, ScalarFormatter
from matplotlib.collections import LineCollection
from matplotlib.colors import ListedColormap, to_hex, CenteredNorm, TwoSlopeNorm, LightSource, Normalize
from matplotlib.lines import Line2D
from matplotlib import patheffects as pe
from matplotlib.path import Path as MplPath
from matplotlib.gridspec import GridSpec
from matplotlib.patches import PathPatch
import matplotlib.patheffects as pe
import matplotlib.transforms as mtransforms
import matplotlib.cm as cm

from mpl_toolkits.axes_grid1 import make_axes_locatable
from mpl_toolkits.axes_grid1.inset_locator import inset_axes

import cmocean

from scipy.interpolate import RegularGridInterpolator, griddata, RBFInterpolator
from scipy.spatial import cKDTree
import scipy.io as sio
from scipy.io import loadmat
from scipy.ndimage import gaussian_filter
from scipy.ndimage import median_filter, label

import cartopy.crs as ccrs
import cartopy.feature as cfeature
from cartopy.mpl.ticker import LongitudeFormatter, LatitudeFormatter
