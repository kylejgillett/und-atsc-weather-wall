##########################################################
# CL61 CEILOMETER TIME-HEIGHT PLOT SCRIPT (WIDE LAYOUT)
#  (c) KYLE J GILLETT, UNIVERSITY OF NORTH DAKOTA, 2026
##########################################################

print("############\nSCRIPT RUNNING\n############")

import time as comp_time
st = comp_time.time()

import warnings
warnings.filterwarnings("ignore")

import sys
import os
from datetime import datetime, timezone
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import matplotlib.dates as mdates
from matplotlib.colors import LogNorm, Normalize

# get script dir
script_dir = os.path.dirname(os.path.abspath(__file__))
project_root = os.path.abspath(os.path.join(script_dir, ".."))

# get the parent dir
if project_root not in sys.path:
    sys.path.append(project_root)

# import modules from sub dirs
from utils.utils import *
from utils.figure import wide_figure_builder
from get_data.get_ceilometer_data import get_ceilometer_data
from utils.style import *


# plot settings
hours = 24
max_height_km = 15      # top of the full depth panels (the CL61 reports up to 15.7 km)
low_height_km = 4       # top of the boundary layer panels
M_TO_KM = 0.001

# color limits
BETA_MIN, BETA_MAX = 1e-7, 1e-4     # attenuated backscatter, 1/(m*sr), log scale
LDR_MIN, LDR_MAX = 0.0, 0.6         # linear depolarization ratio
# only draw data that stands clear of the instrument noise, as a multiple of the noise level
# at that height. The depolarization ratio needs a stronger signal than the backscatter does
BETA_SNR_MIN = 3
LDR_SNR_MIN = 6

# what each stretch of a color scale usually is, written beside the colorbars as (lower edge, label).
# the label's second line is the one drawn next to the bar.
# depolarization ranges are from figure 19 of the CL61 user guide, backscatter ranges are approximate
BETA_BANDS = [(BETA_MIN, "HAZE, SMOKE\nAEROSOL"), (1e-6, "VIRGA, SNOW\nCLOUD ICE"), (1e-5, "DENSE CLOUD\nCLOUD LIQUID")]
LDR_BANDS = [(LDR_MIN, "HAZE\nLIQUID"), (0.1, "DUST\nRAIN"), (0.2, "MIX, DUST\nSNOW / ICE"), (0.4, "GRAUPEL\nICE CRYSTALS")]
# the same depolarization ranges as one word each, for the footer statistics
LDR_TYPES = [(0.4, "ice"), (0.2, "snow/ice"), (0.1, "rain/mixed"), (LDR_MIN, "liquid")]

# site metadata for the figure subtitle
site_name = "Vaisala CL61 Ceilometer Backscatter & Depolarization"
site_info = "University of North Dakota, Grand Forks, ND"


def style_axis(ax, grid=True):
    ax.set_facecolor(PANEL_BG)
    ax.tick_params(axis="x", colors=TEXT_SECONDARY, labelsize=12, pad=8)
    ax.tick_params(axis="y", colors=TEXT_SECONDARY, labelsize=13)
    for label in ax.get_xticklabels() + ax.get_yticklabels():
        label.set_fontweight("bold")
    for spine in ax.spines.values():
        spine.set_color(SPINE_COLOR)
        spine.set_linewidth(1.3)

    if grid:
        ax.grid(True, color=GRID_COLOR, linewidth=0.8, alpha=0.35)


# colorbar beside one panel, styled like figure_builder's. `bands` are written down its right
# side in place of an axis label, with a break in the bar where one band meets the next
def panel_colorbar(fig, ax, mappable, bands, vmax, log=False, ticks=None, extend="both"):
    pos = ax.get_position()
    cax = fig.add_axes([0.934, pos.y0, 0.011, pos.height], facecolor=FIGURE_BG)
    cbar = fig.colorbar(mappable, cax=cax, orientation="vertical", ticks=ticks, extend=extend, extendrect=True)
    cbar.ax.tick_params(axis="y", which="both", colors=TEXT_PRIMARY, labelsize=9, length=0, pad=6)
    for tick in cbar.ax.get_yticklabels():
        tick.set_fontweight("bold")
    cbar.outline.set_edgecolor(COLORBAR_EDGE)
    cbar.outline.set_linewidth(0.9)

    edges = [edge for edge, label in bands] + [vmax]
    for (low, label), high in zip(bands, edges[1:]):
        middle = np.sqrt(low * high) if log else (low + high) / 2
        cax.text(3.3, middle, label, transform=cax.get_yaxis_transform(), ha="left", va="center", rotation=270, fontsize=7,
                 fontweight="bold", color=TEXT_SECONDARY, linespacing=1.3, multialignment="center")
    for edge in edges[1:-1]:
        cax.plot([0, 1], [edge, edge], transform=cax.get_yaxis_transform(), color=FIGURE_BG, linewidth=1.6)
        cax.plot([3.3, 4.7], [edge, edge], transform=cax.get_yaxis_transform(), color=TEXT_MUTED, linewidth=1.0, clip_on=False)

    return cbar


# one line x labels: the hour on every tick, with the date added on the 00Z ticks
def utc_tick_label(x, pos):
    tick = mdates.num2date(x, tz=timezone.utc)
    if tick.hour == 0:
        return f"00Z {tick:%m/%d}"
    return f"{tick:%H}Z"


# one line of text inside the top of a panel
def panel_title(ax, title):
    ax.annotate(title, xy=(0, 1), xycoords="axes fraction", xytext=(9, -8), textcoords="offset points", ha="left", va="top",
                fontsize=11.5, fontweight="bold", color=TEXT_PRIMARY, zorder=20,
                bbox=dict(facecolor=PANEL_BG, alpha=0.80, edgecolor="none", pad=3.5))


# median depolarization ratio with the particle type it points to, for the footer statistics
def depol_summary(values):
    ldr = np.ma.median(values)
    if np.ma.is_masked(ldr):
        return "--"
    return f"{ldr:.2f} ({next(name for edge, name in LDR_TYPES if ldr >= edge)})"



# get data
now_utc = datetime.now(timezone.utc)

try:
    ds = get_ceilometer_data(hours=hours, max_range_m=max_height_km / M_TO_KM, max_retries=4)
except RuntimeError as e:
    print(f"ERROR: NO CEILOMETER FIGURE WAS BUILT.....{e}")
    sys.exit(1)

if ds.sizes["time"] < 2:
    print("ERROR: NO CEILOMETER FIGURE WAS BUILT.....NOT ENOUGH PROFILES IN THE WINDOW")
    sys.exit(1)

times = pd.to_datetime(ds["time"].values)
height_km = ds["range"].values * M_TO_KM
latest_time = times[-1]
print(f"    CEILOMETER DATA LOADED.....{latest_time}")

beta_att = ds["beta_att"].values
depol = ds["linear_depol_ratio"].values
cloud_base_km = ds["cloud_base_heights"].values * M_TO_KM

# put an empty profile on each side of long data gaps so pcolormesh
# doesn't stretch the profiles next to an outage across it
mesh_times = times.values
step = np.median(np.diff(mesh_times))
for idx in np.where(np.diff(mesh_times) > 5 * step)[0][::-1]:
    edges = [mesh_times[idx] + step, mesh_times[idx + 1] - step]
    mesh_times = np.insert(mesh_times, idx + 1, edges)
    beta_att = np.insert(beta_att, [idx + 1, idx + 1], np.nan, axis=0)
    depol = np.insert(depol, [idx + 1, idx + 1], np.nan, axis=0)

# hide everything that's lost in the noise (noise grows with height squared)
noise = (ds["beta_noise"] * ds["range"] ** 2).transpose("time", "range").values
for idx in np.where(np.diff(times.values) > 5 * step)[0][::-1]:
    noise = np.insert(noise, [idx + 1, idx + 1], np.nan, axis=0)
snr = np.nan_to_num(beta_att / noise, nan=0.0)
beta_att = np.ma.masked_where(snr < BETA_SNR_MIN, beta_att)
depol = np.ma.masked_where((snr < LDR_SNR_MIN) | ~np.isfinite(depol), depol)



# build figure
fig = plt.figure(figsize=(21.6, 8.4), dpi=100, facecolor=FIGURE_BG)  # 2160x840 px: a full width row on the wall

# define all axes: one column for the full depth and one for the boundary layer,
# each with a backscatter panel over a depolarization panel
COLUMNS = [(0.040, max_height_km, 3, f"0 TO {max_height_km} km"), (0.500, low_height_km, 1, f"LOWEST {low_height_km} km")]
beta_axes = []
depol_axes = []
for left, top_km, tick_km, depth in COLUMNS:
    for row_axes, bottom in [(beta_axes, 0.489), (depol_axes, 0.107)]:
        ax = fig.add_axes([left, bottom, 0.422, 0.362])
        style_axis(ax)
        ax.set_ylim(0, top_km)
        ax.yaxis.set_major_locator(plt.MultipleLocator(tick_km))
        ax.yaxis.set_major_formatter(plt.FuncFormatter(lambda v, _: f"{v:g}"))
        ax.set_xlim(times[0], times[-1])
        ax.xaxis.set_major_locator(mdates.HourLocator(byhour=range(0, 24, 3), tz=timezone.utc))
        ax.xaxis.set_major_formatter(plt.FuncFormatter(utc_tick_label))
        row_axes.append(ax)

for ax in beta_axes:
    ax.tick_params(axis="x", labelbottom=False)
for ax in [beta_axes[0], depol_axes[0]]:
    ax.set_ylabel("HEIGHT (km AGL)", color=TEXT_SECONDARY, fontsize=12, fontweight="bold")


###########################
# BACKSCATTER AXES
###########################
for ax, (left, top_km, tick_km, depth) in zip(beta_axes, COLUMNS):
    beta_mesh = ax.pcolormesh(mesh_times, height_km, beta_att.T, cmap="turbo", norm=LogNorm(vmin=BETA_MIN, vmax=BETA_MAX),
                              shading="nearest", rasterized=True)

    # cloud bases: a small dot every 30 minutes along each stretch of detections, so the backscatter between
    # the dots stays visible. counting from the start of each stretch means a brief detection still gets a dot
    spacing = max(1, round(np.timedelta64(30, "m") / step))
    for layer in range(cloud_base_km.shape[1]):
        detected = cloud_base_km[:, layer] > 0
        index = np.arange(len(times))
        stretch_start = np.maximum.accumulate(np.where(detected & ~np.r_[False, detected[:-1]], index, 0))
        keep = detected & ((index - stretch_start) % spacing == 0)
        ax.scatter(times[keep], cloud_base_km[keep, layer], s=9, color=TEXT_PRIMARY, edgecolors="k", linewidths=0.4, zorder=5,
                   label="CLOUD BASE" if layer == 0 else None)

    panel_title(ax, f"ATTENUATED BACKSCATTER (1/m·sr)   •   {depth}")

panel_colorbar(fig, beta_axes[-1], beta_mesh, BETA_BANDS, BETA_MAX, log=True)
leg = beta_axes[-1].legend(fontsize=10.5, loc="upper right", bbox_to_anchor=(0.996, 0.985), borderaxespad=0, facecolor=PANEL_BG, edgecolor="none", framealpha=0.80, handletextpad=0.2, markerscale=2)
for text in leg.get_texts():
    text.set_fontweight("bold")
    text.set_color(TEXT_PRIMARY)


###########################
# DEPOLARIZATION AXES
###########################
for ax, (left, top_km, tick_km, depth) in zip(depol_axes, COLUMNS):
    depol_mesh = ax.pcolormesh(mesh_times, height_km, depol.T, cmap="viridis", norm=Normalize(vmin=LDR_MIN, vmax=LDR_MAX),
                               shading="nearest", rasterized=True)
    panel_title(ax, f"LINEAR DEPOLARIZATION RATIO   •   {depth}")

panel_colorbar(fig, depol_axes[-1], depol_mesh, LDR_BANDS, LDR_MAX, ticks=np.arange(LDR_MIN, LDR_MAX + 0.01, 0.1), extend="max")


###########################
# LATEST OB TEXT
###########################
# the lowest two cloud bases of the latest profile (the footer has room for two)
latest_bases = cloud_base_km[-1]
latest_bases = np.sort(latest_bases[np.isfinite(latest_bases) & (latest_bases > 0)])[:2]
if latest_bases.size > 0:
    bases_str = ", ".join(f"{base:.2f} km" for base in latest_bases)
else:
    bases_str = "NONE DETECTED"

# 24 hr statistics: the lowest base, and how much of the time a base was detected overhead
all_bases = np.where(cloud_base_km > 0, cloud_base_km, np.nan)
cloud_overhead = np.isfinite(all_bases).any(axis=1)
lowest_str = f"{np.nanmin(all_bases):.2f} km" if cloud_overhead.any() else "--"

textstr = (f"Latest Ob:   "
    f"CLOUD BASE {bases_str}  •  "
    f"24HR LOWEST BASE {lowest_str}  •  "
    f"24HR CLOUD OVERHEAD {100 * cloud_overhead.mean():.0f}%  •  "
    f"24HR DEPOL ABOVE 2 KM {depol_summary(depol[:, height_km > 2])}  •  "
    f"LOWEST 1 KM {depol_summary(depol[:, height_km <= 1])}")


###########################
# BUILD FILENAME
###########################
os.makedirs(os.path.join(project_root, "staged_figures", "ceilometer"), exist_ok=True)
filename = build_filename("staged_figures/ceilometer/", "ceilometer", now_utc)


###########################
# BUILD FIG
###########################
wide_figure_builder(
    fig,
    beta_axes[0],
    title=f"Clifford Hall {hours} hr Ceilometer Timeseries",
    subtitle=f"{site_name} • {site_info}",
    valid=(f"Valid • {latest_time.strftime('%Y-%m-%d %H:%MZ')}"),
    footer_left=textstr,
    save_path=filename,)

plt.close(fig)
print("    FINISHED CEILOMETER FIGURE")


elapsed_time = comp_time.time() - st

print("############\n"
    f"SCRIPT FINISHED: time: "
    f"{comp_time.strftime('%H:%M:%S', comp_time.gmtime(elapsed_time))}\n"
    "############")
