import matplotlib.patches as mpatches
from matplotlib.colors import to_rgba
import cartopy.crs as ccrs

from get_data.get_nws_headlines import get_nws_headlines
from utils.nws_alert_colors import (
    NWS_ALERT_COLORS,
    NWS_ALERT_DEFAULT_COLOR,
)


# Radar-style colors for short-fused warnings
SBW_COLORS = {
    "Tornado Warning": "#FF0000",
    "Severe Thunderstorm Warning": "#FFFF00",
    "Flash Flood Warning": "#00FF00",
    "Special Marine Warning": "#00FFFF",
    "Snow Squall Warning": "#8A2BE2",
}


def _add_colors(gdf, colors):

    gdf = gdf.copy()
    gdf["_plot_color"] = (gdf["event"].map(colors).fillna(NWS_ALERT_DEFAULT_COLOR))
    return gdf


def add_nws_headlines(ax,bbox=None,show_wwa=True,show_sbw=True,wwa_alpha=0.35,sbw_alpha=0.65,edgecolor="black",linewidth=0.4,zorder=20,legend=False):

    if bbox is None:
        xmin, xmax, ymin, ymax = ax.get_extent(crs=ccrs.PlateCarree())
        bbox = (xmin, ymin, xmax, ymax)

    sbw, wwa = get_nws_headlines(bbox=bbox)
    wwa = _add_colors( wwa,NWS_ALERT_COLORS,)
    sbw = _add_colors(sbw,SBW_COLORS)

    if show_wwa and not wwa.empty:
        wwa.plot(ax=ax, color=wwa["_plot_color"], edgecolor=edgecolor,
            linewidth=linewidth, alpha=wwa_alpha, transform=ccrs.PlateCarree(), zorder=zorder)

    if show_sbw and not sbw.empty:
        sbw.plot(ax=ax, color=sbw["_plot_color"], edgecolor=edgecolor,
            linewidth=linewidth + 0.1, alpha=sbw_alpha, transform=ccrs.PlateCarree(), zorder=zorder + 0.1)

    if legend:
        handles = {}
        if show_wwa:
            for event in wwa["event"].dropna().unique():
                color = NWS_ALERT_COLORS.get(event,NWS_ALERT_DEFAULT_COLOR)
                handles[event] = mpatches.Patch(facecolor=color, edgecolor=edgecolor, label=event, alpha=wwa_alpha)

        if show_sbw:
            for event in sbw["event"].dropna().unique():
                color = SBW_COLORS.get(event,NWS_ALERT_DEFAULT_COLOR)
                handles[event] = mpatches.Patch(facecolor=color, edgecolor=edgecolor, label=event, alpha=sbw_alpha)

        if handles:
            ax.legend(handles=list(handles.values()), title="NWS Alerts", loc="lower left", fontsize=8, title_fontsize=9, framealpha=0.9)

    return sbw, wwa


########################## RADAR MAP ALERTS ##########################

# the alerts the radar map shows and their colors, most important first
# (drawn on top, listed first in the legend); anything else is left off.
# mostly NWS map colors, except: watches use the SPC convention (red
# tornado, blue severe tstorm) so they aren't mistaken for the yellow/red
# warnings, and extreme cold is brighter than NWS's pure blue, which is
# hard to see on the dark map
RADAR_ALERTS = {
    # storm-based (short-fused) warnings
    "Tornado Warning": "#FF0000",
    "Severe Thunderstorm Warning": "#FFFF00",
    "Extreme Wind Warning": "#FF8C00",
    "Flash Flood Warning": "#00FF00",
    "Snow Squall Warning": "#8A2BE2",
    "Dust Storm Warning": "#CC3300",
    # convective watches
    "Tornado Watch": "#FF4040",
    "Severe Thunderstorm Watch": "#4A90FF",
    # winter
    "Blizzard Warning": "#FF4500",
    "Ice Storm Warning": "#8B008B",
    "Winter Storm Warning": "#FF69B4",
    "Winter Storm Watch": "#4682B4",
    "Winter Weather Advisory": "#7B68EE",
    # wind
    "High Wind Warning": "#DAA520",
    "High Wind Watch": "#B8860B",
    "Wind Advisory": "#D2B48C",
    # cold and fog
    "Extreme Cold Warning": "#3D6BFF",
    "Extreme Cold Watch": "#5F9EA0",
    "Dense Fog Advisory": "#A0A8B4",
}
RADAR_ALERT_RANK = {event: rank for rank, event in enumerate(RADAR_ALERTS)}

# short legend names
ALERT_ABBREVIATIONS = (("Severe Thunderstorm", "SVR"), ("Tornado", "TOR"), ("Winter Weather", "WINTER WX"),
                       ("Extreme", "EXT"), ("Warning", "WARN"), ("Advisory", "ADV"))

CASING = "#1A1A18"


def _abbreviate(event):
    for long, short in ALERT_ABBREVIATIONS:
        event = event.replace(long, short)
    return event.upper()


def _merge_by_event(gdf):
    """One (multi)polygon per event, least important first (so the most
    important is drawn on top). Merging gives a zone-based alert one
    outline instead of every zone's border."""
    gdf = gdf[gdf["event"].isin(RADAR_ALERTS) & gdf.geometry.notna()].copy()
    if gdf.empty:
        return []
    gdf["geometry"] = gdf.geometry.make_valid()
    merged = gdf.dissolve(by="event").geometry
    return sorted(merged.items(), key=lambda item: -RADAR_ALERT_RANK[item[0]])


def add_nws_outlines(ax, bbox=None, sbw_linewidth=2.4, wwa_linewidth=2.0, wwa_fill_alpha=0.22, watch_fill_alpha=0.12,
                     zorder=10.6, legend_loc="upper left", legend_fontsize=10, max_legend_rows=6):
    """
    The RADAR_ALERTS drawn for a radar map, so they don't hide the scan:

    - storm-based warnings are bold outlines with a dark casing, no fill
    - watches, warnings and advisories get a dashed outline over the
      radar and a light fill *under* it (zorder 0.3, just above the
      satellite), so echoes keep their true colors. watches get a
      lighter fill: their big boxes would tint most of the map
    - a legend of the active alerts (abbreviated, most important first)
      goes in the map at legend_loc (None for no legend)
    """
    if bbox is None:
        xmin, xmax, ymin, ymax = ax.get_extent(crs=ccrs.PlateCarree())
        bbox = (xmin, ymin, xmax, ymax)

    sbw, wwa = get_nws_headlines(bbox=bbox)
    data_crs = ccrs.PlateCarree()
    legend_items = {}

    for rank, (event, geometry) in enumerate(_merge_by_event(wwa)):
        color = RADAR_ALERTS[event]
        fill_alpha = watch_fill_alpha if event.endswith("Watch") else wwa_fill_alpha
        z = zorder + rank * 0.001
        ax.add_geometries([geometry], data_crs, facecolor=color, edgecolor="none", alpha=fill_alpha, zorder=0.3 + rank * 0.001)
        ax.add_geometries([geometry], data_crs, facecolor="none", edgecolor=CASING, linewidth=wwa_linewidth + 1.6, alpha=0.7, zorder=z)
        ax.add_geometries([geometry], data_crs, facecolor="none", edgecolor=color, linewidth=wwa_linewidth,
                          linestyle=(0, (5, 3)), zorder=z + 0.0005)
        legend_items[event] = mpatches.Patch(facecolor=to_rgba(color, min(fill_alpha * 2.5, 1)), edgecolor=color,
                                             linestyle=(0, (3, 1.5)), linewidth=1.5)

    for event, geometry in _merge_by_event(sbw):
        color = RADAR_ALERTS[event]
        ax.add_geometries([geometry], data_crs, facecolor="none", edgecolor=CASING, linewidth=sbw_linewidth + 2, zorder=zorder + 0.1)
        ax.add_geometries([geometry], data_crs, facecolor="none", edgecolor=color, linewidth=sbw_linewidth, zorder=zorder + 0.11)
        legend_items[event] = mpatches.Patch(facecolor="none", edgecolor=color, linewidth=2.2)

    if not legend_items or legend_loc is None:
        return

    events = sorted(legend_items, key=RADAR_ALERT_RANK.get)
    handles = [legend_items[event] for event in events[:max_legend_rows]]
    labels = [_abbreviate(event) for event in events[:max_legend_rows]]
    if len(events) > max_legend_rows:
        handles.append(mpatches.Patch(facecolor="none", edgecolor="none"))
        labels.append(f"+{len(events) - max_legend_rows} MORE")

    legend = ax.legend(handles, labels, loc=legend_loc, title="NWS ALERTS", prop={"size": legend_fontsize, "weight": "bold"},
                       title_fontsize=legend_fontsize, frameon=True, fancybox=False, framealpha=0.88, facecolor="#2C2C2C",
                       edgecolor=CASING, labelcolor="#F5F4EF", handlelength=1.6, handleheight=1.0, borderpad=0.6,
                       labelspacing=0.45)
    legend.get_title().set_color("#F5F4EF")
    legend.get_title().set_fontweight("bold")
    legend.set_zorder(20)
