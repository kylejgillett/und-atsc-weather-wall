##########################################################
#       SINGLE SITE NEXRAD ANALYSIS PLOT SCRIPT
#  (c) KYLE J GILLETT, UNIVERSITY OF NORTH DAKOTA, 2025
##########################################################


print("############\nSCRIPT RUNNING\n############")
import time as comp_time
st = comp_time.time()

import warnings
warnings.filterwarnings("ignore")

import os
from contextlib import contextmanager, redirect_stderr, redirect_stdout
@contextmanager
def suppress_stdout_stderr():
    """A context manager that redirects stdout and stderr to devnull"""
    with open(os.devnull, 'w') as fnull:
        with redirect_stderr(fnull) as err, redirect_stdout(fnull) as out:
            yield (err, out)

with suppress_stdout_stderr():
    import pyart


import numpy as np
import pandas as pd
from datetime import datetime, timedelta
import cartopy.crs as ccrs
import cartopy.feature as cfeature
from metpy.plots import USCOUNTIES
from cartopy.feature import ShapelyFeature
from cartopy.io.shapereader import Reader
from cartopy.io import img_tiles
import matplotlib.pyplot as plt
import sys
import fsspec
from matplotlib import colors
import matplotlib.cm as cm


# get script dir
script_dir = os.path.dirname(os.path.abspath(__file__))

# get the parent dir 
project_root = os.path.abspath(os.path.join(script_dir, ".."))

if project_root not in sys.path:
    sys.path.append(project_root)

# import modules from sub dirs
from utils.utils import *
from utils.map import map_builder, add_range_rings
from utils.town_labels import add_town_labels
from utils.figure import figure_builder
from utils.colormaps import *
from get_data.get_metars import get_metar_data
from get_data.get_nexrad_from_aws import get_radar
from utils.add_nws_headlines import add_nws_headlines, add_nws_outlines

#dt_past = datetime(2026, 9, 3, 18, 20)

# KMVX location, used for the range rings and town labels when there is no scan to read it from
radar_lat, radar_lon = 47.52806, -97.32556

# get nexrad data. if KMVX is unavailable (radar down, no recent scan, AWS problem)
# the map is still built without the scan (header says NO RADAR DATA)
try:
    radar_data, radar_scan_string = get_radar()
    radar_lat, radar_lon = radar_data.latitude['data'][0], radar_data.longitude['data'][0]
    got_radar_data = True
except Exception as e:
    print(f"    KMVX RADAR FAILED -- {e} -- PLOTTING WITHOUT RADAR")
    radar_data = None
    radar_scan_string = None
    got_radar_data = False


#################################
# BUILD MAP
#################################
center_lat = 47.5
center_lon = -97.5
box_size = 1.8

# web mercator: the same projection as the satellite tiles, so cartopy
# draws them as-is instead of reprojecting the image (~5 s)
fig, ax = map_builder(extent=[center_lon-box_size, center_lon+box_size, center_lat-box_size, center_lat+box_size], projection=ccrs.Mercator.GOOGLE,
                      counties=True, map_scale="10m", county_scale="5m", county_alpha=1, county_width=1.5,
                      roads=True, road_alpha=0.5, road_color="#C5C297", road_width=0.6, road_type="local", 
                      satellite=True, satellite_alpha=0.6, dpi=150)  # full wall width (2160 px); dimmed satellite so radar stands out


# placeholder so the figure still builds (says NO METARs) if the metar fetch fails
metar_time = None

#################################
# METAR STATIONS TO PLOT
#################################
# every station this map can plot (a fixed list, saved from the METAR feed),
# thinned to at least METAR_SPACING_KM apart. KEEP_METARS are kept first and
# always plotted; DROP_METARS are never plotted. the town names avoid this
# same list, so they stay off the plotted stations and nowhere else
METAR_STATIONS = os.path.join(project_root, "utils", "nexrad_metar_stations.csv")
METAR_SPACING_KM = 40
KEEP_METARS = ["KFAR", "KGFK", "KBIS", "KMOT", "KJMS", "KDVL", "KBJI", "KBRD", "KDTL",
               "KTVF", "KBWP", "KCKN", "KFFM", "KGPZ", "KINL", "KHIB"]
DROP_METARS = []

from metpy.calc import reduce_point_density
plot_stations = pd.read_csv(METAR_STATIONS)
plot_stations = plot_stations[~plot_stations["stid"].isin(DROP_METARS)].reset_index(drop=True)
keep_metar = plot_stations["stid"].isin(KEEP_METARS).to_numpy()
station_xy = ccrs.LambertConformal().transform_points(ccrs.PlateCarree(), plot_stations["longitude"].to_numpy(),
                                                       plot_stations["latitude"].to_numpy())[:, :2]
plot_stations = plot_stations[reduce_point_density(station_xy, METAR_SPACING_KM * 1000, priority=keep_metar.astype(float)) | keep_metar]

try:
    ###################################################################
    # METAR STATION PLOTS
    ###################################################################
    from metpy.plots import StationPlot, StationPlotLayout, sky_cover
    from matplotlib.patheffects import withStroke
    TEXT_OUTLINE = [withStroke(linewidth=3.0, foreground="#1A1A18")]
    BARB_OUTLINE = [withStroke(linewidth=3.5, foreground="#1A1A18")]

    metar_obs, metar_time = get_metar_data(reduced_to=1000)
    # copy before filtering
    filtered_metars = metar_obs.copy()
    # remove stations with invalid coordinates
    filtered_metars = filtered_metars[np.isfinite(filtered_metars['latitude']) & np.isfinite(filtered_metars['longitude'])]
    # only the thinned station list
    filtered_metars = filtered_metars[filtered_metars['stid'].isin(plot_stations['stid'])]
    # keep only stations near the map domain
    filtered_metars = filtered_metars[(filtered_metars['latitude'] >= center_lat - box_size*3) & (filtered_metars['latitude'] <= center_lat + box_size*3) &
        (filtered_metars['longitude'] >= center_lon - box_size*3) & (filtered_metars['longitude'] <= center_lon + box_size*3)].copy()
    # convert temperature / dewpoint to Fahrenheit
    filtered_metars['air_temperature'] = (filtered_metars['air_temperature'] * 9/5) + 32
    filtered_metars['dew_point_temperature'] = (filtered_metars['dew_point_temperature'] * 9/5) + 32
    # remove obviously bad temperature observations
    bad_metar = ((filtered_metars['air_temperature'] < -100) | (filtered_metars['air_temperature'] > 140) |
        (filtered_metars['dew_point_temperature'] < -100) | (filtered_metars['dew_point_temperature'] > 100))
    filtered_metars = filtered_metars[~bad_metar].reset_index(drop=True)
    # remove stations that cannot be projected onto the map
    xy = ax.projection.transform_points(ccrs.PlateCarree(), filtered_metars['longitude'].to_numpy(), filtered_metars['latitude'].to_numpy())
    valid = np.isfinite(xy[:, 0]) & np.isfinite(xy[:, 1])
    if (~valid).any():
        print(f"    REMOVED {(~valid).sum()} METAR(S) WITH INVALID MAP COORDINATES")
    filtered_metars = filtered_metars[valid].reset_index(drop=True)

    custom_layout = StationPlotLayout()
    custom_layout.add_barb('eastward_wind', 'northward_wind', units='knots', path_effects=BARB_OUTLINE)
    custom_layout.add_value('NW', 'air_temperature', fmt='.0f', color="#FF6B35", fontweight='bold', path_effects=TEXT_OUTLINE)
    custom_layout.add_value('SW', 'dew_point_temperature', fmt='.0f', color="#8FE388", fontweight='bold', path_effects=TEXT_OUTLINE)
    custom_layout.add_symbol('C', 'cloud_coverage', sky_cover, path_effects=TEXT_OUTLINE)
    stationplot = StationPlot(ax, filtered_metars['longitude'], filtered_metars['latitude'], clip_on=True,
                            transform=ccrs.PlateCarree(), fontsize=12, zorder=12, alpha=1, color='white')
    #stationplot.plot_text((1, -3), filtered_metars['stid'], color='white')
    custom_layout.plot(stationplot, filtered_metars)
except: 
    pass

#################################
# RANGE RINGS
#################################
ring_boxes = []
try:
    ring_boxes = add_range_rings(ax, radar_lat, radar_lon, ranges_km=(100, 200))
except Exception as e:
    print(f"    RANGE RINGS FAILED: {e}")

#################################
# NWS ALERTS
#################################
try:
    # warning outlines over the scan, watch/advisory fills under it, legend in the map
    add_nws_outlines(ax, legend_loc="upper left")
except Exception as e:
    print(f"    NWS ALERTS FAILED: {e}")

#################################
# TOWN LABELS
#################################
# the upper-left corner the alert legend can fill (its largest size: 6 rows
# + "+N MORE"), kept clear whether or not alerts are up
ALERT_LEGEND_AREA = (0.0, 0.77, 0.185, 1.0)
STATION_TEXT_BOX = (25, 10, 17, 20)

MAJOR_TOWNS = [
    "Fargo, ND",
    "Jamestown, ND",
    "Bismarck, ND",
    "Grand Forks, ND",
    "Minot, ND",
    "Bemidji, MN",
    "Brainerd, MN",
    "Grand Rapids, MN",
    "Detroit Lakes, MN",
    "Thief River Falls, MN",
    "Wahpeton, ND",
    "Crookston, MN",
    "Fort Frances, ON",
    "Devils Lake, ND",
]

MINOR_TOWNS = [
    "Mayville, ND",
    "Grandin, ND",
    "Valley City, ND",
    "Steele, ND",
    "Enderlin, ND",
    "Ashley, ND",
    "Napoleon, ND",
    "Edgeley, ND",
    "Wing, ND",
    "Warwick, ND",
    "Fort Yates, ND",
    "Mound City, SD",
    "McLaughlin, SD",
    "Britton, SD",
    "Washburn, ND",
    "Elgin, ND",
    "Harvey, ND",
    "Carrington, ND",
    "Lakota, ND",
    "Rugby, ND",
    "Upham, ND",
    "Antler, ND",
    "Starkweather, ND",
    "Langdon, ND",
    "Grafton, ND",
    "Cavalier, ND",
    "Hallock, MN",
    "Roseau, MN",
    "Clearbrook, MN",
    "Middle River, MN",
    "Park Rapids, MN",
    "Waskish, MN",
    "Fergus Falls, MN",
    "Little Falls, MN",
    "Bigfork, MN",
    "Wheaton, MN",
    "Killarney, MB",
    "Sundown, MB",
    "Winkler, MB",
]

# towns named even though they sit in the alert legend's corner: the
# legend draws over them when alerts are up
LEGEND_CORNER_TOWNS = ["Upham, ND", "Antler, ND"]

# single towns written or placed their own way
TOWN_OVERRIDES = {
    "Grand Forks, ND": {"text": "Grand\nForks", "position": "upper right", "nudge": (-4, -14)},
    "Detroit Lakes, MN": {"text": "Detroit\nLakes", "position": "upper right", "nudge": (-8, -18)},
    "Thief River Falls, MN": {"text": "Thief River\nFalls", "position": "upper right", "nudge": (-8, -18)},
    "Grand Rapids, MN": {"text": "Grand\nRapids"},
    "Fort Frances, ON": {"text": "Fort\nFrances"},
    "Devils Lake, ND": {"text": "Devils\nLake"},
}
TOWN_STYLE = dict(color="#F2E4BD", weight="bold", upper=True,
                  outline_color="#000000", outline_width=3.5, outline_alpha=0.55)
MINOR_TOWN_STYLE = dict(fontsize=9, weight="normal", upper=False, color="#ECEAE3", alpha=0.65, dot_size=3)

try:
    # placed from static things only (map, towns, METAR station locations,
    # range ring labels, legend corner), so the same names land in the
    # same spots every run
    station_lats, station_lons = plot_stations["latitude"].to_numpy(), plot_stations["longitude"].to_numpy()
    # the radar marker counts as one more station, so its town is named beside it
    station_lats = np.append(station_lats, radar_lat)
    station_lons = np.append(station_lons, radar_lon)
    add_town_labels(ax, towns=MAJOR_TOWNS, minor_towns=MINOR_TOWNS, minor_style=MINOR_TOWN_STYLE,
                    avoid=(station_lons, station_lats), avoid_size=STATION_TEXT_BOX,
                    avoid_rects=[ALERT_LEGEND_AREA] + ring_boxes, over_rects=LEGEND_CORNER_TOWNS,
                    overrides=TOWN_OVERRIDES, **TOWN_STYLE)
except Exception as e:
    print(f"    TOWN LABELS FAILED: {e}")

#################################
# PLOT RADAR DATA
#################################  
if got_radar_data:
    try:
        gatefilter = pyart.filters.GateFilter(radar_data)
        gatefilter.exclude_below('reflectivity', 10)
        gatefilter.exclude_equal('reflectivity', 2)
        gatefilter.exclude_equal('reflectivity', 1)
        display = pyart.graph.RadarMapDisplay(radar_data)
        rad_display = display.plot_ppi_map(field= 'reflectivity',
                         sweep=0,
                         ax=ax,
                         vmin=-32,
                         vmax=95,
                         title_flag = False,
                         colorbar_flag = False,
                         cmap=rs_expertreflect_cmap,
                         resolution='10m',
                         lat_lines=None, 
                         lon_lines=None,
                         add_grid_lines=False,
                         #gatefilter=gatefilter
                         zorder=5,
                         alpha=0.9)
    except Exception as e:
        print(f"    KMVX RADAR PLOT FAILED -- {e}")
        got_radar_data = False


norm = colors.Normalize(vmin=-32, vmax=95)
sm = cm.ScalarMappable(cmap=rs_expertreflect_cmap, norm=norm)
sm.set_array([])

now_utc = datetime.now(timezone.utc)
nexrad_filename = build_filename("staged_figures/local_nexrad_analysis/", f"local_nexrad_analysis", now_utc)


# labels that depend on the scan. without one the time shown is the script run time
if got_radar_data:
    valid_label = f"VALID • {radar_scan_string}z  •  ELEVATION: 0.5°"
    radar_footer = f"KMVX • {radar_scan_string}Z"
else:
    valid_label = f"NO RADAR DATA  •  {now_utc.strftime('%Y-%m-%d | %H:%M')}z"
    radar_footer = "KMVX • NO RADAR DATA"

figure_builder(fig, ax,
    title="KMVX • Mayville, ND",
    subtitle="WSR-88D Level 2 Base Reflectivity",
    valid=f"{valid_label}   •   {metar_time[11:16] + 'z' if metar_time else 'NO'} METARs",
    mappable=sm,
    cbar_title="Equivalent Reflectivity Factor",
    cbar_units="dBZ",
    cbar_ticks=np.arange(-30, 100, 5),
    footer_left=radar_footer,
    save_path=nexrad_filename)

plt.close()

elapsed_time = comp_time.time() - st
print(f"############\nSCRIPT FINISHED: time: {comp_time.strftime("%H:%M:%S", comp_time.gmtime(elapsed_time))}\n############")







# # def build_map(extent=[-122, -73, 21, 56], projection=ccrs.LambertConformal()):

# #     fig = plt.figure(figsize=(20, 10), dpi=250)
# #     fig.set_facecolor('#009946')
# #     ax = plt.axes(projection=projection)
# #     ax.set_extent(extent)
# #     ax.set_box_aspect(0.6)

# #     ax.add_feature(cfeature.STATES, edgecolor='white', alpha=0.2, linestyle='-', linewidth=2.5, zorder=10)
# #     ax.add_feature(cfeature.LAND, facecolor="#1a2637", alpha=0.3, zorder=0.1)
# #     ax.add_feature(USCOUNTIES.with_scale('5m'), alpha=0.7, edgecolor='white', linestyle=':', lw=1, zorder=9)
# #     nd_roads = ShapelyFeature(Reader('./utils/tl_2024_38_prisecroads/tl_2024_38_prisecroads.shp').geometries(),
# #                                ccrs.PlateCarree(), edgecolor='navy', lw=0.8, alpha=0.4, facecolor='none', zorder=11.5)
# #     ax.add_feature(nd_roads)

# #     mn_roads = ShapelyFeature(Reader('./utils/tl_2024_27_prisecroads/tl_2024_27_prisecroads.shp').geometries(),
# #                                ccrs.PlateCarree(), edgecolor='navy', lw=0.8, alpha=0.4, facecolor='none', zorder=11.5)
# #     ax.add_feature(mn_roads)
    
# #     satellite = img_tiles.GoogleTiles(style='satellite')
# #     ax.add_image(satellite, 10) 

# #     # rails = ShapelyFeature(Reader('../map-elements/tl_2024_us_rails/tl_2024_us_rails.shp').geometries(),
# #     #                            ccrs.PlateCarree(), edgecolor='yellow', ls=':', lw=0.5, alpha=0.6, facecolor='none', zorder=11)
# #     # ax.add_feature(rails)

# #     # apply tight layout to the figure (keeps things tiddy)
# #     plt.tight_layout()

# #     # return the figure axis
# #     return fig, ax

# # fig, ax = build_map(extent=[center_lon-box_size, center_lon+box_size, center_lat-box_size, center_lat+box_size],
# #                     projection=ccrs.Mercator())



# ###################################################################
# # ADD NWS HEADLINES
# ###################################################################
# #add_nws_headlines(ax, zorder=4, legend=True)

    
# # #################################
# # # ADD MAP EXTRAS
# # #################################
# # # plot title, add one to the left with model name and data names, add another to the right with time info
# # plt.figtext(0.08, 1.03, f'  KMVX LEVEL 2 BASE REFLECTIVITY', weight='bold', ha='left', fontsize=25, color='white')
# # #plt.figtext(0.08, 1.03, f'  KGGW LEVEL 2 BASE REFLECTIVITY', weight='bold', ha='left', fontsize=25, color='white')
# # plt.figtext(0.08, 1.00, f'   VALID: {radar_scan_string}z - ELEVATION: 0.5°  |  {metar_time[11:16]}z METARs', ha='left', fontsize=18, color='white')
# # plt.figtext(0.915, 1.04, f' ', ha='left', fontsize=20)
# # # colorbar for filled contour

# # Define the colormap and norm

# # cbar = plt.colorbar(sm, ax=ax,  aspect=70, fraction=0.02, orientation='horizontal', pad=-0.01, extendrect=True)
# # cbar.set_label("Equivalent Reflectivity Factor (dBZ)", fontsize=15, color='white') 


# # plt.figtext(0.915, 1.04, f' ', ha='left', fontsize=20)
# # plt.figtext(0.915, -0.01, f' ', ha='left', fontsize=20)
# # cax = fig.add_axes([0.91, 0.024, 0.01, 0.95])
# # cbar = fig.colorbar(sm, cax=cax, orientation='vertical', ticks=np.arange(-30, 100, 5), extendrect=True)
# # cax.text(3, 0.5, "Equivalent Reflectivity Factor (dBZ)", 
# #          ha='left',va='center',rotation=270, color='white',fontsize=12,fontweight='bold',transform=cax.transAxes)
# # cbar.ax.tick_params(axis='y', labelcolor='white') 
# # for t in cbar.ax.get_yticklabels():
# #     t.set_fontweight('bold')
# #     t.set_fontsize(9)
# # cbar.ax.set_facecolor('black')


# # # add UND logo
# # from PIL import Image
# # img = Image.open('utils/images/und-logo.png')
# # #                  side-side  up-down  size   size
# # imgax = fig.add_axes([0.83, 1.01, 0.06, 0.06], anchor='SE', zorder=3)
# # plt.figtext(0.81, 0.995, f'ATMOSPHERIC SCIENCES', ha='left', weight='bold', fontsize=10, color='white')
# # imgax.imshow(img)
# # imgax.axis('off')

# #plt.savefig(nexrad_filename, bbox_inches="tight")