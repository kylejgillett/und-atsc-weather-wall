##########################################################
#     ASOS/AWOS TIMESERIES PLOT SCRIPT (WIDE LAYOUT)
#  (c) KYLE J GILLETT, UNIVERSITY OF NORTH DAKOTA, 2025
##########################################################

print("############\nSCRIPT RUNNING\n############")

import time as comp_time
st = comp_time.time()

import warnings
warnings.filterwarnings("ignore")

import sys
import os
from datetime import datetime, timezone
from zoneinfo import ZoneInfo
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import matplotlib.dates as mdates
from matplotlib.colors import to_rgba
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from matplotlib.ticker import FuncFormatter
from matplotlib.patheffects import withStroke

# get script dir
script_dir = os.path.dirname(os.path.abspath(__file__))
project_root = os.path.abspath(os.path.join(script_dir, ".."))

# get the parent dir
if project_root not in sys.path:
    sys.path.append(project_root)

# import modules from sub dirs
from utils.utils import *
from utils.figure import wide_figure_builder
from utils.sunset import sun_times
from get_data.get_asos_obs import get_asos_obs
from get_data.get_climate_stats import get_climate_stats
from get_data.get_nws_icon import get_nws_icon
from utils.style import *


# this figure follows the look of the GFK NWS forecast meteogram (build_gfk_forecast_meteogram.py):
# 06Z to 06Z day bands, the line plots stacked above a strip of shaded rows, the legends in a column
# to the right of the axes, and on the far right a card of the latest ob above a card of climate stats
TEXT_OUTLINE = [withStroke(linewidth=2.2, foreground=PANEL_BG)]
# each day on the figure runs 06Z to 06Z (midnight to midnight CST)
DAY_START = pd.Timedelta(hours=6)

# axes span (figure fraction); legends sit in the column to the right, then the latest ob and climate cards
AX_LEFT = 0.040
AX_WIDTH = 0.620
OBS_RECT = [0.765, 0.482, 0.220, 0.360]
CLIMATE_RECT = [0.765, 0.078, 0.220, 0.388]
# every station on the wall is on Central time
LOCAL_TZ = ZoneInfo("America/Chicago")

INHG_TO_MB = 33.8639

PRECIP_TYPE_COLORS = {
    "Rain": RAIN_COLOR,
    "Snow": SNOW_COLOR,
    "Wintry Mix": MIX_COLOR,
    "Freezing Rain": FZRA_COLOR,
    "Thunderstorms": TSTM_COLOR,
    "Unknown": POP_COLOR,
}

PRECIP_TYPE_LABELS = {
    "Rain": "RAIN",
    "Snow": "SNOW",
    "Wintry Mix": "MIX/SLEET",
    "Freezing Rain": "FZ RAIN",
    "Thunderstorms": "T-STORMS",
    "Unknown": "UNKNOWN PRECIP",
}



# an empty card (figure fraction rect) to write text on, in 0 to 1 coordinates
def add_card(fig, rect):
    card = fig.add_axes(rect, facecolor=PANEL_BG)
    card.set(xlim=(0, 1), ylim=(0, 1), xticks=[], yticks=[])
    for spine in card.spines.values():
        spine.set_color(SPINE_COLOR)
    return card


# text on a card: a value by default, right aligned in its column
def card_text(card, x, y, text, size=13.5, color=TEXT_PRIMARY, weight="bold", ha="right"):
    card.text(x, y, text, ha=ha, va="center", fontsize=size, fontweight=weight, color=color)


# the label of a card row, left aligned
def card_label(card, x, y, text):
    card_text(card, x, y, text, size=11.5, color=TEXT_SECONDARY, weight="medium", ha="left")


# format a card value, "--" when missing
def card_value(value, fmt=".0f", unit="°"):
    if pd.isna(value):
        return "--"
    text = format(value, fmt)
    # a value that rounds to zero from below would print as "-0"
    if float(text) == 0:
        text = format(0.0, fmt)
    return text + unit


def style_axis(ax, grid=True):
    ax.set_facecolor(PANEL_BG)
    ax.tick_params(axis="x", colors=TEXT_SECONDARY, labelsize=10.5, pad=5)
    ax.tick_params(axis="y", colors=TEXT_SECONDARY, labelsize=10.5, pad=3)
    for spine in ax.spines.values():
        spine.set_color(SPINE_COLOR)
        spine.set_linewidth(1.0)

    if grid:
        ax.grid(True, color=GRID_COLOR, linewidth=0.8, alpha=0.65)


def bold_ticks(ax):
    for label in ax.get_xticklabels() + ax.get_yticklabels():
        label.set_fontweight("bold")


def side_legend(ax, handles, loc="upper left", anchor_y=1.0):
    leg = ax.legend(handles=handles, ncol=1, fontsize=9, loc=loc, bbox_to_anchor=(1.012, anchor_y),
                    borderaxespad=0, frameon=False, handlelength=2.0, handletextpad=0.6, labelspacing=0.45)
    for text in leg.get_texts():
        text.set_fontweight("bold")
        text.set_color(TEXT_PRIMARY)

    return leg


# one line x labels: the hour on every tick, with the date added on the 00Z ticks
def utc_tick_label(x, pos):
    tick = mdates.num2date(x, tz=timezone.utc)
    if tick.hour == 0:
        return f"00Z {tick:%m/%d}"
    return f"{tick:%H}Z"


# NWS conditions icon code (api.weather.gov/icons) for an ob: its weather first, otherwise its sky cover
# (None when the ob has neither)
def nws_icon_code(ob):

    wx = ob["wxcodes"] if isinstance(ob["wxcodes"], str) else ""
    blowing_snow = "BLSN" in wx
    wx = wx.replace("BLSN", "").replace("DRSN", "")

    freezing = "FZRA" in wx or "FZDZ" in wx
    liquid = not freezing and ("RA" in wx or "DZ" in wx)
    snow = "SN" in wx or "SG" in wx
    sleet = "PL" in wx

    if "FC" in wx:
        return "tornado"
    if "TS" in wx:
        return "tsra"
    if freezing:
        return "snow_fzra" if snow else "fzra"
    if sleet:
        return "snow_sleet" if snow else "rain_sleet" if liquid else "sleet"
    if liquid:
        return "rain_snow" if snow else "rain_showers" if "SH" in wx else "rain"
    if snow or blowing_snow:
        return "blizzard" if blowing_snow and ob["vsby"] <= 0.25 else "snow"
    if "FG" in wx or "BR" in wx:
        return "fog"
    if "FU" in wx:
        return "smoke"
    if "HZ" in wx:
        return "haze"
    if "DU" in wx or "SA" in wx or "DS" in wx or "SS" in wx:
        return "dust"

    sky = {0.0: "skc", 0.19: "few", 0.44: "sct", 0.75: "bkn", 1.0: "ovc"}.get(ob["sky_cover"])
    if sky is None:
        return None
    # the windy version of the sky icons at 20 kt sustained or gusts to 30 kt
    windy = ob["sknt"] >= 20 or ob["gust"] >= 30
    return f"wind_{sky}" if windy else sky


# index of the ob closest to each `interval` mark (used to space out the wind arrows)
def get_annotation_indices(df, interval="6h"):

    times = pd.to_datetime(df["valid"])
    targets = pd.date_range(
        times.iloc[0].ceil(interval),
        times.iloc[-1].floor(interval),
        freq=interval)
    indices = []
    for target in targets:
        idx = np.abs(times - target).argmin()
        indices.append(idx)
    return sorted(set(indices))


# precip type from the METAR weather codes of an ob ("" when no precip is reported)
def precip_type(wxcodes):
    if not isinstance(wxcodes, str):
        return ""
    if "TS" in wxcodes:
        return "Thunderstorms"
    if "FZRA" in wxcodes or "FZDZ" in wxcodes:
        return "Freezing Rain"
    liquid = "RA" in wxcodes or "DZ" in wxcodes
    frozen = "SN" in wxcodes or "SG" in wxcodes or "IC" in wxcodes
    if "PL" in wxcodes or (liquid and frozen):
        return "Wintry Mix"
    if frozen:
        return "Snow"
    if liquid:
        return "Rain"
    if "UP" in wxcodes or "GR" in wxcodes or "GS" in wxcodes:
        return "Unknown"
    return ""



# define stations to get data for and set some metadata: type, name, lat / lon, elevation and
# the station's climate site (Walhalla has none, so it uses Cavalier 7NW)
stations = {
    "GFK": ["ASOS", "Grand Forks International Airport, ND", "47.94, -97.18", "843 ft", "KGFK"],
    "FAR": ["ASOS", "Hector International Airport, ND", "46.92, -96.81", "899 ft", "KFAR"],
    "DVL": ["AWOS", "Devils Lake Municipal Airport, ND", "48.12, -98.92", "1457 ft", "KDVL"],
    "TVF": ["AWOS", "Thief River Falls Regional Airport, MN", "48.07, -96.18", "1115 ft", "KTVF"],
    "96D": ["AWOS", "Walhalla Airport, ND", "48.93, -97.90", "953 ft", "USC00321435"],
}

hours = 96


# get station data and build the plot
now_utc = datetime.now(timezone.utc)

built_stations = []
failed_stations = []

for id_num, station_id in enumerate(stations):

    station_type, station_name, latlon, elevation, climate_id = stations[station_id]
    lat, lon = [float(value) for value in latlon.split(",")]

    if id_num > 0:
        comp_time.sleep(5)

    # get data
    try:
        df = get_asos_obs(station_id, hours=hours, max_retries=4)

    except RuntimeError as e:
        print(f"    WARNING: SKIPPING {station_id}.....{e}")
        failed_stations.append(station_id)
        continue

    if df is None or len(df) < 2:
        print(f"    WARNING: NO DATA FOR {station_id}")
        failed_stations.append(station_id)
        continue

    df = df.copy().reset_index(drop=True)


    print(f"    {station_id} DATA LOADED.....{df['valid'].iloc[-1]}")
    times = df["valid"]
    start = times.iloc[0]
    end = times.iloc[-1]

    # each ob fills the strip rows until the next ob (capped so an outage shows as a gap)
    ob_width = times.diff().shift(-1).fillna(times.diff().median()).clip(upper=pd.Timedelta(hours=2))
    ob_width = (ob_width / pd.Timedelta(days=1)).to_numpy()


    # build figure
    fig = plt.figure(figsize=(21.6, 8.4), dpi=100, facecolor=FIGURE_BG)  # 2160x840 px: a full width row on the wall

    # define all axes: temperature, wind and pressure, then a sky / weather / visibility / precip strip along the bottom
    ax1 = fig.add_axes([AX_LEFT, 0.580, AX_WIDTH, 0.262])               # temperature
    ax3 = fig.add_axes([AX_LEFT, 0.413, AX_WIDTH, 0.151], sharex=ax1)   # wind
    ax4 = fig.add_axes([AX_LEFT, 0.265, AX_WIDTH, 0.132], sharex=ax1)   # pressure
    ax2 = fig.add_axes([AX_LEFT, 0.107, AX_WIDTH, 0.142], sharex=ax1)   # strip


    # apply base settings to all axes
    for ax in [ax1, ax2, ax3, ax4]:
        style_axis(ax)
    ax2.grid(False)

    # the time labels go on the strip, the bottom axis
    for ax in [ax1, ax3, ax4]:
        ax.tick_params(axis="x", labelbottom=False)
    ax2.xaxis.set_major_locator(mdates.HourLocator(byhour=[0, 6, 12, 18], tz=timezone.utc))
    ax2.xaxis.set_major_formatter(FuncFormatter(utc_tick_label))
    ax2.set_xlim(start, end)


    # alternate shading for each 06Z to 06Z day
    days = pd.date_range((start - DAY_START).floor("D") + DAY_START, end, freq="D")
    for i, day in enumerate(days):
        day_start = max(day, start)
        day_end = min(day + pd.Timedelta(days=1), end)
        for ax in [ax1, ax2, ax3, ax4]:
            if i % 2 == 0:
                ax.axvspan(day_start, day_end, color=TEXT_PRIMARY, alpha=0.035, linewidth=0, zorder=0)
            ax.axvline(day, color=SPINE_COLOR, linewidth=0.8, alpha=0.6, zorder=1)

        # day name centered in the band (skip slivers too narrow to label)
        if (day_end - day_start) >= pd.Timedelta(hours=10):
            ax1.text(day_start + (day_end - day_start) / 2, 1.012, day.strftime("%a %m/%d").upper(), transform=ax1.get_xaxis_transform(),
                     ha="center", va="bottom", fontsize=10, fontweight="bold", color=TEXT_SECONDARY, zorder=9, clip_on=False)

    # the day each ob belongs to, and how close to the axis edge a label has to be kept inside it
    ob_day = (times - DAY_START).dt.floor("D")
    edge = pd.Timedelta(hours=2.5)


    ###########################
    # TEMPERATURE AXIS
    ###########################
    # feels like only where it differs from the air temp (wind chill or heat index)
    feels_like = df["feel"].where((df["feel"] - df["tmpf"]).abs() > 0.5)
    ax1.plot(times, df["dwpf"], color=DEWP_COLOR, linewidth=2.0, zorder=4)
    ax1.plot(times, feels_like, color=FEEL_COLOR, linewidth=1.8, linestyle=":", zorder=4)
    ax1.plot(times, df["tmpf"], color=TEMP_COLOR, linewidth=4.2, zorder=5)
    ax1.axhline(32, color=FREEZE_COLOR, linewidth=1.1, linestyle="--", alpha=0.70, zorder=1)

    # axis max/min: every line stays inside a small edge pad, with extra room above
    # the temperature curve for its labels
    lines_low = np.nanmin([df["dwpf"].min(), feels_like.min(), df["tmpf"].min()])
    lines_high = df["tmpf"].max()
    temp_range = max(lines_high - lines_low, 10) / (1 - 0.17 - 0.06)
    ax1.set_ylim(lines_low - 0.06 * temp_range, lines_high + 0.17 * temp_range)
    ax1.yaxis.set_major_locator(plt.MultipleLocator(10))
    ax1.set_ylabel("Temperature °F", color=TEXT_PRIMARY, fontsize=10, fontweight="bold", labelpad=4)

    # temperature written above the curve every 3 hr (not right at the edges, where the label would leave the axis)
    for idx in get_annotation_indices(df, interval="3h"):
        x = df.loc[idx, "valid"]
        y = df.loc[idx, "tmpf"]
        if pd.isna(y) or x - start < pd.Timedelta(hours=1) or end - x < pd.Timedelta(hours=1):
            continue
        ax1.scatter(x, y, s=26, color=TEMP_COLOR, edgecolors=PANEL_BG, linewidths=0.9, zorder=7)
        ax1.annotate(f"{y:.0f}°", xy=(x, y), xytext=(0, 8), textcoords="offset points",
                     ha="center", va="bottom", fontsize=10.5, fontweight="bold", color=TEXT_PRIMARY, path_effects=TEXT_OUTLINE, zorder=8)

    temp_handles = [
        Line2D([], [], color=TEMP_COLOR, linewidth=4.2, label="TEMP"),
        Line2D([], [], color=DEWP_COLOR, linewidth=2.0, label="DEWPOINT"),
        Line2D([], [], color=FEEL_COLOR, linewidth=1.8, linestyle=":", label="FEELS LIKE"),
        Line2D([], [], color=FREEZE_COLOR, linewidth=1.1, linestyle="--", label="FREEZING"),
    ]
    side_legend(ax1, temp_handles)


    ###########################
    # WIND AXIS
    ###########################
    ax3.plot(times, df["sknt"], color=WIND_COLOR, linewidth=2.6, zorder=4)
    ax3.scatter(times, df["gust"], s=42, color=GUST_COLOR, edgecolors=PANEL_BG, linewidths=0.7, zorder=5)

    # headroom above the data for the row of direction arrows
    wind_max = max(20, np.nanmax([df["sknt"].max(), df["gust"].max()])) * 1.55
    ax3.set_ylim(0, wind_max)
    ax3.yaxis.set_major_locator(plt.MaxNLocator(4, integer=True))
    ax3.set_ylabel("Wind kt", color=TEXT_PRIMARY, fontsize=10, fontweight="bold", labelpad=4)

    # fixed-length arrows every 6 hr pointing the way the wind blows toward
    wind_idx = get_annotation_indices(df, interval="6h")
    ax3.quiver(times.iloc[wind_idx], np.full(len(wind_idx), wind_max * 0.86), df["u_norm"].iloc[wind_idx], df["v_norm"].iloc[wind_idx],
               pivot="middle", scale=1 / 0.32, scale_units="inches", width=0.0017, headwidth=4.5, headlength=4.5, headaxislength=4,
               color=TEXT_PRIMARY, zorder=6, path_effects=[withStroke(linewidth=1.6, foreground=PANEL_BG)])

    # peak gust of each day, labeled beside its marker (to the left of it at the right edge of the axis)
    for _, day_obs in df.groupby(ob_day):
        if day_obs["gust"].notna().any():
            idx = day_obs["gust"].idxmax()
            x = df.loc[idx, "valid"]
            ha, offset = ("right", -8) if end - x < edge else ("left", 8)
            ax3.annotate(f"G{df.loc[idx, 'gust']:.0f}", xy=(x, df.loc[idx, "gust"]), xytext=(offset, 0), textcoords="offset points",
                         ha=ha, va="center", fontsize=11.5, fontweight="bold", color=TEXT_PRIMARY, path_effects=TEXT_OUTLINE, zorder=8)

    wind_handles = [
        Line2D([], [], color=WIND_COLOR, linewidth=2.6, label="WIND"),
        Line2D([], [], color=GUST_COLOR, marker="o", linestyle="None", markersize=6.5, label="GUST"),
        Line2D([], [], color=TEXT_PRIMARY, marker=r"$\rightarrow$", linestyle="None", markersize=11, label="DIRECTION"),
    ]
    side_legend(ax3, wind_handles)


    ###########################
    # PRESSURE AXIS
    ###########################
    # sea level pressure where the station reports it (most AWOS sites don't), otherwise the altimeter setting
    if df["mslp"].notna().mean() >= 0.5:
        pressure, pressure_label = df["mslp"], "MSLP"
    else:
        pressure, pressure_label = df["alti"] * INHG_TO_MB, "ALTIMETER"

    ax4.plot(times, pressure, color=MSLP_COLOR, linewidth=2.6, zorder=4)
    if pressure.notna().any():
        pressure_pad = max(2, 0.15 * (pressure.max() - pressure.min()))
        ax4.set_ylim(pressure.min() - pressure_pad, pressure.max() + pressure_pad)
    ax4.yaxis.set_major_locator(plt.MaxNLocator(4, integer=True))
    ax4.set_ylabel("Pressure mb", color=TEXT_PRIMARY, fontsize=10, fontweight="bold", labelpad=4)

    side_legend(ax4, [Line2D([], [], color=MSLP_COLOR, linewidth=2.6, label=pressure_label)])

    ###########################
    # SKY / WX / VIS / PRECIP STRIP
    ###########################
    # four rows, top to bottom: sky cover (brighter = cloudier), reported weather as METAR codes,
    # visibility (brighter = lower visibility), and 1 hr precip colored by type
    # (more opaque = heavier, precip with no measurable liquid is drawn faint)
    sky_alpha = np.where(df["sky_cover"].notna(), 0.06 + 0.84 * df["sky_cover"].fillna(0), 0.0)
    ax2.bar(times, 0.86, bottom=3.07, width=ob_width, color=[to_rgba(SKY_COLOR, a) for a in sky_alpha],
            align="edge", linewidth=0, zorder=3)

    # weather: one cell per run of obs with the same codes, labeled only when the text fits in the cell
    # (each character of the label takes about 0.6% of the axis width)
    axis_days = (end - start) / pd.Timedelta(days=1)
    wx = df["wxcodes"].fillna("")
    for _, run in wx.groupby((wx != wx.shift()).cumsum()):
        if run.iloc[0] == "":
            continue
        run_start = times.loc[run.index[0]]
        run_days = ob_width[run.index[0]:run.index[-1] + 1].sum()
        ax2.bar(run_start, 0.86, bottom=2.07, width=run_days, color=WX_COLOR, align="edge", linewidth=0, zorder=3)
        if run_days / axis_days >= 0.006 * (len(run.iloc[0]) + 1):
            ax2.text(run_start + pd.Timedelta(days=run_days / 2), 2.5, run.iloc[0], ha="center", va="center", fontsize=8.5,
                     fontweight="bold", color=TEXT_PRIMARY, path_effects=TEXT_OUTLINE, zorder=6, clip_on=True)

    if not (wx != "").any():
        ax2.text(0.5, 2.5, "NO WEATHER REPORTED", transform=ax2.get_yaxis_transform(),
                 ha="center", va="center", fontsize=8.5, fontweight="bold", color=TEXT_MUTED, zorder=6)

    vis_alpha = 0.9 * np.clip((10 - df["vsby"].fillna(10)) / 10, 0, 1)
    ax2.bar(times, 0.86, bottom=1.07, width=ob_width, color=[to_rgba(VIS_COLOR, a) for a in vis_alpha],
            align="edge", linewidth=0, zorder=3)

    # lowest visibility of each day, labeled when it drops under 7 miles
    # (the label is kept clear of the axis edges, and skipped when there isn't room after the last one)
    last_label = None
    for _, day_obs in df.groupby(ob_day):
        if day_obs["vsby"].min() < 7:
            idx = day_obs["vsby"].idxmin()
            x = df.loc[idx, "valid"] + pd.Timedelta(days=ob_width[idx] / 2)
            x = min(max(x, start + edge), end - edge)
            if last_label is not None and x - last_label < pd.Timedelta(hours=8):
                continue
            last_label = x
            ax2.text(x, 1.5, f"{df.loc[idx, 'vsby']:g} mi", ha="center", va="center",
                     fontsize=8.5, fontweight="bold", color=TEXT_PRIMARY, path_effects=TEXT_OUTLINE, zorder=6, clip_on=True)

    ob_type = df["wxcodes"].apply(precip_type)
    ob_type = ob_type.where((ob_type != "") | ~(df["p01i"] > 0), "Unknown")
    precip_alpha = np.where(ob_type != "", 0.35 + 0.65 * np.clip(df["p01i"].fillna(0) / 0.10, 0, 1), 0.0)
    ax2.bar(times, 0.86, bottom=0.07, width=ob_width, color=[to_rgba(PRECIP_TYPE_COLORS.get(ptype, POP_COLOR), a)
            for ptype, a in zip(ob_type, precip_alpha)], align="edge", linewidth=0, zorder=3)

    ax2.set_ylim(0, 4)
    ax2.set_yticks([0.5, 1.5, 2.5, 3.5])
    ax2.set_yticklabels(["PRECIP", "VIS", "WX", "SKY"])
    ax2.tick_params(axis="y", labelsize=9.5)
    for row_edge in (1, 2, 3):
        ax2.axhline(row_edge, color=SPINE_COLOR, linewidth=0.6, zorder=2)

    # legend lists only the precip types actually drawn
    drawn_types = set(ob_type) - {""}
    strip_handles = [Patch(facecolor=SKY_COLOR, label="SKY COVER"), Patch(facecolor=VIS_COLOR, label="VIS < 10 MI")]
    strip_handles += [Patch(facecolor=color, label=PRECIP_TYPE_LABELS[ptype])
                      for ptype, color in PRECIP_TYPE_COLORS.items() if ptype in drawn_types]
    side_legend(ax2, strip_handles)


    for ax in [ax1, ax2, ax3, ax4]:
        bold_ticks(ax)


    ###########################
    # LATEST OB CARD
    ###########################
    obs = add_card(fig, OBS_RECT)
    latest = df.iloc[-1]

    # the local day of the latest ob (06Z to 06Z, same as the day bands) and its sunrise and sunset
    today = (end - DAY_START).floor("D")
    sunrise, sunset = sun_times(lat, lon, today)

    # change over the last `hrs` hours, from the ob closest to that time (nan when there is none within 45 min)
    def change_over(series, hrs):
        gap = (times - (end - pd.Timedelta(hours=hrs))).abs()
        if gap.min() > pd.Timedelta(minutes=45):
            return np.nan
        return series.iloc[-1] - series.iloc[gap.argmin()]

    card_text(obs, 0.07, 0.925, "LATEST OB", size=14, ha="left")
    card_text(obs, 0.93, 0.925, f"{end:%H:%MZ}  •  {end.astimezone(LOCAL_TZ):%-I:%M %p %Z}", size=11.5, color=TEXT_VALID)
    obs.hlines([0.858, 0.478], 0.07, 0.93, color=SPINE_COLOR, linewidth=0.8)

    # top of the card: NWS conditions icon, the temperature in large type, then a few lines of text.
    # with no icon (no weather or sky cover reported) the temperature takes its place
    icon = get_nws_icon(nws_icon_code(latest), day=sunrise <= end < sunset)
    if icon is not None:
        icon_ax = obs.inset_axes([0.07, 0.52, 0.185, 0.30])
        icon_ax.imshow(icon, interpolation="lanczos")
        icon_ax.set(xticks=[], yticks=[])
        for spine in icon_ax.spines.values():
            spine.set_color(SPINE_COLOR)

    card_text(obs, 0.07 if icon is None else 0.30, 0.660, card_value(latest["tmpf"]), size=42, color=TEMP_COLOR, ha="left")

    # sky cover, weather codes (when reported), feels like and the 24 hr temperature change, centered on the icon
    sky_names = {0.0: "CLEAR", 0.19: "FEW CLOUDS", 0.44: "SCATTERED", 0.75: "BROKEN", 1.0: "OVERCAST"}
    top_lines = [
        (sky_names.get(latest["sky_cover"]), TEXT_PRIMARY, "bold"),
        (latest["wxcodes"] if isinstance(latest["wxcodes"], str) else None, TEXT_PRIMARY, "bold"),
        (f"Feels like {card_value(latest['feel'])}", FEEL_COLOR, "bold"),
        (f"24 hr  {card_value(change_over(df['tmpf'], 24), '+.0f')}", TEXT_SECONDARY, "medium"),
    ]
    top_lines = [line for line in top_lines if line[0]]
    spacing = 0.082 if len(top_lines) > 3 else 0.095
    for i, (text, color, weight) in enumerate(top_lines):
        y = 0.668 + spacing * ((len(top_lines) - 1) / 2 - i)
        card_text(obs, 0.635, y, text, size=12.5, color=color, weight=weight, ha="left")

    # bottom of the card: two columns of label / value rows
    if pd.isna(latest["sknt"]):
        wind = "--"
    elif latest["sknt"] == 0:
        wind = "CALM"
    else:
        wind = f"{wind_to_dir(latest['u'], latest['v'])} {latest['sknt']:.0f} kt"

    left_rows = [
        ("Dewpoint", card_value(latest["dwpf"]), DEWP_COLOR),
        ("Humidity", card_value(latest["relh"], unit="%"), TEXT_PRIMARY),
        ("Visibility", card_value(latest["vsby"], "g", " mi"), TEXT_PRIMARY),
        ("1 hr precip", card_value(latest["p01i"], ".2f", '"'), RAIN_COLOR),
    ]
    right_rows = [
        ("Wind", wind, WIND_COLOR),
        ("Gust", card_value(latest["gust"], unit=" kt"), GUST_COLOR),
        ("MSLP" if pressure_label == "MSLP" else "Altim.", card_value(pressure.iloc[-1], ".1f", " mb"), MSLP_COLOR),
        ("3 hr trend", card_value(change_over(pressure, 3), "+.1f", ""), MSLP_COLOR),
    ]
    for x_label, x_value, rows in [(0.07, 0.455, left_rows), (0.545, 0.93, right_rows)]:
        for y, (label, value, color) in zip([0.395, 0.290, 0.185, 0.080], rows):
            card_label(obs, x_label, y, label)
            card_text(obs, x_value, y, value, color=color)
    obs.vlines(0.50, 0.035, 0.440, color=SPINE_COLOR, linewidth=0.8)


    ###########################
    # CLIMATE CARD
    ###########################
    card = add_card(fig, CLIMATE_RECT)
    card_text(card, 0.07, 0.926, "CLIMATE", size=14, ha="left")
    card.hlines([0.861, 0.165], 0.07, 0.93, color=SPINE_COLOR, linewidth=0.8)

    # sunrise, sunset and day length along the bottom of the card (computed, so every station has them)
    daylight = round((sunset - sunrise) / pd.Timedelta(minutes=1))
    sun_cells = [
        (0.07, 0.335, "Rise", f"{sunrise.astimezone(LOCAL_TZ):%-I:%M %p}"),
        (0.385, 0.635, "Set", f"{sunset.astimezone(LOCAL_TZ):%-I:%M %p}"),
        (0.675, 0.93, "Day", f"{daylight // 60}h {daylight % 60:02d}m"),
    ]
    for x_label, x_value, label, value in sun_cells:
        card_label(card, x_label, 0.083, label)
        card_text(card, x_value, 0.083, value, size=12.5, color=FEEL_COLOR)

    try:
        climate = get_climate_stats(climate_id, today)
    except RuntimeError as e:
        print(f"    WARNING: NO CLIMATE DATA FOR {station_id}.....{e}")
        climate = None

    if climate is None:
        climate_site = "unavailable"
        card_text(card, 0.5, 0.50, "NO CLIMATE DATA", size=11.5, color=TEXT_MUTED, ha="center")

    else:
        climate_site = f"{climate['name']} ({climate_id}) • 1991-2020 normals"
        card_text(card, 0.93, 0.926, "1991-2020 NORMALS", size=9.5, color=TEXT_MUTED, weight="medium")
        card.vlines(0.50, 0.200, 0.815, color=SPINE_COLOR, linewidth=0.8)
        rows_y = [0.595, 0.482, 0.369, 0.256]

        # left half, today: observed so far (from the obs on this figure), normal and record. highs in red, lows in blue
        today_temps = df.loc[ob_day == today, "tmpf"]
        card_text(card, 0.07, 0.787, f"TODAY {today:%m/%d}", size=11, color=TEXT_VALID, ha="left")
        card_text(card, 0.335, 0.696, "HI", size=10.5, color=HIGH_COLOR)
        card_text(card, 0.455, 0.696, "LO", size=10.5, color=LOW_COLOR)

        today_rows = [
            ("So far", today_temps.max(), today_temps.min()),
            ("Normal", climate["normal_high"], climate["normal_low"]),
            ("Record", climate["record_high"], climate["record_low"]),
        ]
        for y, (label, high, low) in zip(rows_y, today_rows):
            card_label(card, 0.07, y, label)
            card_text(card, 0.335, y, card_value(high), color=HIGH_COLOR)
            card_text(card, 0.455, y, card_value(low), color=LOW_COLOR)

        # the year each record was set, right under its value
        card_text(card, 0.335, 0.295, climate["record_high_year"], size=10, color=TEXT_MUTED)
        card_text(card, 0.455, 0.295, climate["record_low_year"], size=10, color=TEXT_MUTED)

        # right half, month to date (through yesterday) and its departure from normal.
        # departures are colored: warmer red / colder blue, wetter green / snowier blue / below normal tan
        card_text(card, 0.545, 0.787, f"{today:%b} TO DATE".upper(), size=11, color=TEXT_VALID, ha="left")
        card_text(card, 0.93, 0.696, "VS NORM", size=10.5, color=TEXT_SECONDARY)

        month_rows = [
            ("Temp", "month_temp", ".1f", "°", HIGH_COLOR, LOW_COLOR),
            ("Precip", "month_pcpn", ".2f", '"', RAIN_COLOR, FEEL_COLOR),
            ("Snow", "month_snow", ".1f", '"', SNOW_COLOR, FEEL_COLOR),
        ]
        for y, (label, key, fmt, unit, above_color, below_color) in zip(rows_y, month_rows):
            departure = climate[f"{key}_dep"]
            card_label(card, 0.545, y, label)
            card_text(card, 0.785, y, card_value(climate[key], fmt, unit))
            card_text(card, 0.93, y, card_value(departure, "+" + fmt, ""), size=11.5,
                      color=TEXT_SECONDARY if pd.isna(departure) else above_color if departure >= 0 else below_color)

        # snow on the ground at the latest report
        card_label(card, 0.545, rows_y[3], "Snow depth")
        card_text(card, 0.93, rows_y[3], card_value(climate["snow_depth"], unit='"'), color=SNOW_COLOR)


    ###########################
    # BUILD FILENAME
    ###########################
    filename = build_filename("staged_figures/asos_timeseries/", "asos_timeseries", now_utc, variant=f"0{id_num}-{station_id}")



    ###########################
    # BUILD FIG
    ###########################
    wide_figure_builder(
        fig,
        ax1,
        title=f"{station_id} • {station_name}",
        subtitle=f"{station_type} Observations • Climate Normals",
        valid=f"Last {hours // 24} days • Latest Observation: {end:%Y-%m-%d %H:%MZ}",
        footer_left=(f"Obs: {station_id} {station_type} • {station_name} • {latlon} • Elev: {elevation}"
                     f"    |    Climate: {climate_site}"),
        save_path=filename,)


    plt.close(fig)
    built_stations.append(station_id)
    print(f"    FINISHED {station_id} TIMESERIES")


print()

if built_stations:
    print(f"    BUILT ASOS TIMESERIES: {', '.join(built_stations)}")

if failed_stations:
    print(f"    SKIPPED ASOS TIMESERIES: {', '.join(failed_stations)}")

if not built_stations:
    print("ERROR: NO ASOS TIMESERIES WERE BUILT")
    sys.exit(1)

elapsed_time = comp_time.time() - st

print("############\n"
    f"SCRIPT FINISHED: time: "
    f"{comp_time.strftime('%H:%M:%S', comp_time.gmtime(elapsed_time))}\n"
    "############")
