##########################################################
#      CL61 CEILOMETER TIME-HEIGHT PLOT SCRIPT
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
from utils.figure import figure_builder
from get_data.get_ceilometer_data import get_ceilometer_data
from utils.style import *


# plot settings
hours = 24
max_height_km = 12
M_TO_KM = 0.001

# color limits
BETA_MIN, BETA_MAX = 1e-7, 1e-4     # attenuated backscatter, 1/(m*sr), log scale
LDR_MIN, LDR_MAX = 0.0, 0.6         # linear depolarization ratio
# only draw data that stands clear of the instrument noise, as a multiple of the noise level
# at that height. The depolarization ratio needs a stronger signal than the backscatter does
BETA_SNR_MIN = 3
LDR_SNR_MIN = 6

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


# colorbar beside one panel, styled like figure_builder's
def panel_colorbar(fig, ax, mappable, label, ticks=None, extend="both"):
    pos = ax.get_position()
    cax = fig.add_axes([0.915, pos.y0, 0.016, pos.height], facecolor=FIGURE_BG)
    cbar = fig.colorbar(mappable, cax=cax, orientation="vertical", ticks=ticks, extend=extend, extendrect=True)
    cbar.ax.tick_params(axis="y", which="both", colors=TEXT_PRIMARY, labelsize=9, length=0, pad=6)
    for tick in cbar.ax.get_yticklabels():
        tick.set_fontweight("bold")
    cbar.outline.set_edgecolor(COLORBAR_EDGE)
    cbar.outline.set_linewidth(0.9)
    cax.text(3.4, 0.5, label, ha="left", va="center", rotation=270, color=TEXT_PRIMARY, fontsize=11, fontweight="bold", transform=cax.transAxes)
    return cbar


# one line x labels: the hour on every tick, with the date added on the 00Z ticks
def utc_tick_label(x, pos):
    tick = mdates.num2date(x, tz=timezone.utc)
    if tick.hour == 0:
        return f"00Z {tick:%m/%d}"
    return f"{tick:%H}Z"


# two lines of text above a panel: the variable name, then how to read the colors
def panel_subtitle(ax, name, color_key):
    ax.text(0.0, 1.072, name, transform=ax.transAxes, ha="left", va="bottom",
            fontsize=11.5, fontweight="bold", color=TEXT_PRIMARY)
    ax.text(0.0, 1.014, color_key, transform=ax.transAxes, ha="left", va="bottom",
            fontsize=11, fontweight="medium", color=TEXT_SECONDARY)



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
fig = plt.figure(figsize=(15, 10), dpi=100, facecolor=FIGURE_BG)  # 1500x1000 px: same as the maps, two-across on the wall

# define all axes
ax1 = fig.add_axes([0.055, 0.490, 0.835, 0.340])
ax2 = fig.add_axes([0.055, 0.090, 0.835, 0.340], sharex=ax1)

for ax in [ax1, ax2]:
    style_axis(ax)
    ax.set_ylim(0, max_height_km)
    ax.set_ylabel("HEIGHT (km AGL)", color=TEXT_SECONDARY, fontsize=12, fontweight="bold")
    ax.yaxis.set_major_formatter(plt.FuncFormatter(lambda v, _: f"{v:g}"))

ax1.tick_params(axis="x", labelbottom=False)
ax2.set_xlim(times[0], times[-1])
ax2.xaxis.set_major_locator(mdates.HourLocator(byhour=range(0, 24, 3), tz=timezone.utc))
ax2.xaxis.set_major_formatter(plt.FuncFormatter(utc_tick_label))


###########################
# BACKSCATTER AXIS
###########################
beta_mesh = ax1.pcolormesh(mesh_times, height_km, beta_att.T, cmap="turbo", norm=LogNorm(vmin=BETA_MIN, vmax=BETA_MAX),
                           shading="nearest", rasterized=True)
panel_colorbar(fig, ax1, beta_mesh, "Backscatter (1/m·sr)")

# cloud bases
for layer in range(cloud_base_km.shape[1]):
    ax1.scatter(times, cloud_base_km[:, layer], s=5, color=TEXT_PRIMARY, edgecolors="k", linewidths=0.3, zorder=5,
                label="CLOUD BASE" if layer == 0 else None)

panel_subtitle(ax1, "ATTENUATED BACKSCATTER COEFFICIENT",
               "blue: haze & aerosol   •   green to orange: ice cloud, virga, snow   •   red: liquid cloud base, dense cloud")
leg = ax1.legend(fontsize=10.5, loc="lower right", bbox_to_anchor=(1.0, 1.008), borderaxespad=0, frameon=False, handletextpad=0.2, markerscale=3.5)
for text in leg.get_texts():
    text.set_fontweight("bold")
    text.set_color(TEXT_PRIMARY)


###########################
# DEPOLARIZATION AXIS
###########################
depol_mesh = ax2.pcolormesh(mesh_times, height_km, depol.T, cmap="viridis", norm=Normalize(vmin=LDR_MIN, vmax=LDR_MAX),
                            shading="nearest", rasterized=True)
panel_colorbar(fig, ax2, depol_mesh, "Depolarization Ratio", ticks=np.arange(LDR_MIN, LDR_MAX + 0.01, 0.1), extend="max")

panel_subtitle(ax2, "LINEAR DEPOLARIZATION RATIO",
               "PARTICLE SHAPE: purple (below 0.1): liquid droplets, haze   •   blue (0.1 to 0.3): dust, smoke, mixed liquid & ice"
               "   •   green to yellow (above 0.3): ice crystals, snow")


###########################
# LATEST OB TEXT
###########################
latest_bases = cloud_base_km[-1]
latest_bases = latest_bases[np.isfinite(latest_bases) & (latest_bases > 0)]
if latest_bases.size > 0:
    bases_str = "   •   ".join(f"{base:.2f} km" for base in np.sort(latest_bases))
else:
    bases_str = "NONE DETECTED"
textstr = f"Latest Cloud Bases (AGL):    {bases_str}"


###########################
# BUILD FILENAME
###########################
os.makedirs(os.path.join(project_root, "staged_figures", "ceilometer"), exist_ok=True)
filename = build_filename("staged_figures/ceilometer/", "ceilometer", now_utc)


###########################
# BUILD FIG
###########################
figure_builder(
    fig,
    ax1,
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
