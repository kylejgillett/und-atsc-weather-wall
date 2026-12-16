##########################################################
#       REGIONAL RAP AND SAT ANALYSIS PLOTS SCRIPT
#  (c) KYLE J GILLETT, UNIVERSITY OF NORTH DAKOTA, 2026
##########################################################

print("############\nSCRIPT RUNNING\n############")

import time as comp_time
st = comp_time.time()

import warnings
warnings.filterwarnings("ignore")

from matplotlib.colors import PowerNorm, Normalize
import matplotlib.cm as cm
import scipy.ndimage as ndimage
import metpy.calc as mpcalc
from metpy.plots import USCOUNTIES
from metpy.units import units
import cartopy.crs   as ccrs
import matplotlib.pyplot as plt
from datetime import datetime, timezone
import numpy as np
import sys
import os
import xarray as xr
import goes2go

# get script dir
script_dir = os.path.dirname(os.path.abspath(__file__))

# get the parent dir 
project_root = os.path.abspath(os.path.join(script_dir, ".."))

if project_root not in sys.path:
    sys.path.append(project_root)

# import modules from sub dirs
from utils.colormaps import *
from utils.utils import *
from get_data.get_metars import get_metar_data
from get_data.get_rap_data import analysis
from get_data.get_goes_from_aws import download_goes19_day_night, subset_goes_to_map
from get_data.get_radar_mosaic import get_latest_mrms
from get_data.get_wpc_bulletin import plot_bulletin
from utils.add_nws_headlines import add_nws_headlines
from utils.map import map_builder
from utils.figure import figure_builder


# parse date information for sat data download
utc_date = datetime.now(timezone.utc)
utc_doy = utc_date.timetuple().tm_yday
if utc_doy < 100:
    utc_doy = f'0{utc_doy}'
else:
    utc_doy = str(utc_doy)
utc_now = [utc_date.strftime("%Y"), utc_date.strftime("%m"), utc_date.strftime("%d"), utc_date.strftime("%H"), utc_doy]




# set up rap retrieval 
# GFK CENTERED
center_lat, center_lon = 46.841203, -98.777673
# center_lat, center_lon = 30.564, -87.167

box_size   = 4.5 # 6.5
west = center_lon  - box_size
east = center_lon  + box_size
south = center_lat - box_size
north = center_lat + box_size

# pull rap data. if every RAP source fails (AWS, NOMADS, THREDDS), the map
# is still built without the MSLP contours (footer says NO RAP)
raw_data = None
valid_date = None
try:
    raw_data = analysis(center_lat, center_lon, box_size=12)

    # LATS & LONS
    lats = raw_data.variables['lat'][:]
    lons = raw_data.variables['lon'][:]

    # PRES LEVS
    pres_levs = raw_data['isobaric'][:]
    pres_levs = pres_levs / 100

    # DATE INFO
    data_date = None

    for time_var in ["time", "time1", "time2", "time3", "time4"]:
        if time_var in raw_data:
            try:
                data_date = np.atleast_1d(raw_data[time_var].values)[0]
                break
            except Exception:
                continue

    if data_date is None:
        raise RuntimeError("Could not find RAP valid time.")

    valid_date = f"{data_date}"


    # BASIC DATA EXTRACTION
    ghgt_iso = ndimage.gaussian_filter(raw_data.variables['Geopotential_height_isobaric'][0], sigma=0.75)
    temp_iso = ndimage.gaussian_filter(raw_data.variables['Temperature_isobaric'][0], sigma=0.75) - 273.15
    uwnd_iso = ndimage.gaussian_filter(raw_data.variables['u-component_of_wind_isobaric'][0], sigma=0.75) * 1.94384
    vwnd_iso = ndimage.gaussian_filter(raw_data.variables['v-component_of_wind_isobaric'][0], sigma=0.75) * 1.94384

    pres_sfc = ndimage.gaussian_filter(raw_data.variables['MSLP_MAPS_System_Reduction_msl'][0], sigma=0.75)
    temp_sfc = ndimage.gaussian_filter(raw_data.variables['Temperature_height_above_ground'][0], sigma=0.75) - 273.15
    uwnd_sfc = ndimage.gaussian_filter(raw_data.variables['u-component_of_wind_height_above_ground'][0], sigma=0.75) * 1.94384
    vwnd_sfc = ndimage.gaussian_filter(raw_data.variables['v-component_of_wind_height_above_ground'][0], sigma=0.75) * 1.94384
    relh_sfc = ndimage.gaussian_filter(raw_data.variables['Relative_humidity_height_above_ground'][0], sigma=0.75)
    dwpt_sfc = mpcalc.dewpoint_from_relative_humidity(temp_sfc*units.degC, relh_sfc*units.percent)
except Exception as e:
    print(f"    RAP FAILED -- {e} -- PLOTTING WITHOUT RAP")
    raw_data = None
    valid_date = None





# get radar mosaic data. if MRMS is unavailable the map is still built without it (footer says NO)
radar_data = None
radar_time = None
try:
    radar_data, radar_lat, radar_lon, radar_time = get_latest_mrms(north+5, south-5, west-10, east+10)
except Exception as e:
    print(f"    MRMS FAILED -- {e} -- PLOTTING WITHOUT RADAR")
    radar_data = None

# placeholder so the figure still builds (footer says NO METARs) if the metar fetch fails
metar_time = None

# get metar data
try:
    metar_obs, metar_time = get_metar_data(reduced_to=50000)

    # copy before filtering
    filtered_metars = metar_obs.copy()
    # remove stations with invalid coordinates
    filtered_metars = filtered_metars[np.isfinite(filtered_metars['latitude']) & np.isfinite(filtered_metars['longitude'])]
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
except:
    pass

# get satellite data. if GOES is unavailable the map is still built without it (footer
# says NO GOES), and the file is closed and deleted once the subset is in memory, even on errors
# visible while the sun is up at the map center, infrared at night
sat_type = "GOES-19 Band 02 Visible"
sat_kind = "visible"
sat_time_str = "NO"
sat_image = None
try:
    sat_file, sat_kind = download_goes19_day_night(center_lat, center_lon, utc_now[0], utc_now[4], utc_now[3])
except Exception as e:
    print(f"    GOES DOWNLOAD FAILED -- {e}")
    sat_file = None

if sat_kind == "ir":
    sat_type = "GOES-19 Band 13 Infrared"

if sat_file is not None:
    xrds_sat = None
    try:
        xrds_sat = xr.open_dataset(sat_file)
        sat_valid = datetime.fromisoformat(xrds_sat.time_coverage_start.replace("Z", "+00:00"))
        sat_image, sat_crs, sat_extent = subset_goes_to_map(xrds_sat, west-5, east+5, south+2, north-2, pad_km=250)
        sat_image = sat_image.load()
        sat_time_str = sat_valid.strftime("%H:%MZ")
    except Exception as e:
        print(f"    GOES SATELLITE FAILED -- {e}")
        sat_image = None
    finally:
        if xrds_sat is not None:
            xrds_sat.close()
        # remove temporary GOES file after use
        try:
            os.remove(sat_file)
            print(f"    GOES TEMP FILE REMOVED.....{os.path.basename(sat_file)}")
        except OSError as e:
            print(f"    WARNING: Could not remove GOES temp file: {e}")








# build map
fig, ax = map_builder(extent=[west, east, south, north], 
                      terrain=True, terrain_zoom=8, state_color='white', border_color='white')
ax.set_extent((west, east, south, north),crs=ccrs.PlateCarree())
fig.canvas.draw()

###################################################################
# SATELLITE
###################################################################
if sat_image is not None and sat_kind == "ir":
    # brightness temperature (K -> C)
    ax.imshow(sat_image.values - 273.15, origin="upper", extent=sat_extent, transform=sat_crs, cmap=goes_ir_cmap,
              norm=Normalize(vmin=-70, vmax=30), interpolation="nearest",
              regrid_shape=1200, alpha=0.85, zorder=1)
elif sat_image is not None:
    ax.imshow(sat_image.values, origin="upper", extent=sat_extent, transform=sat_crs, cmap="gray",
              norm=PowerNorm(gamma=0.55, vmin=0.0, vmax=1.1), interpolation="nearest",
              regrid_shape=1200, alpha=0.85, zorder=1)




##################################################################
# METAR STATION PLOTS
##################################################################
try:
    # remove stations that cannot be projected onto the map
    xy = ax.projection.transform_points(ccrs.PlateCarree(), filtered_metars['longitude'].to_numpy(), filtered_metars['latitude'].to_numpy())
    valid = np.isfinite(xy[:, 0]) & np.isfinite(xy[:, 1])
    if (~valid).any():
        print(f"    REMOVED {(~valid).sum()} METAR(S) WITH INVALID MAP COORDINATES")
    filtered_metars = filtered_metars[valid].reset_index(drop=True)

    from metpy.plots import StationPlot, StationPlotLayout, sky_cover
    from matplotlib.patheffects import withStroke
    TEXT_OUTLINE = [withStroke(linewidth=3.0, foreground="#1A1A18")]
    BARB_OUTLINE = [withStroke(linewidth=3.5, foreground="#1A1A18")]

    custom_layout = StationPlotLayout()
    custom_layout.add_barb('eastward_wind', 'northward_wind', units='knots', path_effects=BARB_OUTLINE)
    custom_layout.add_value('NW', 'air_temperature', fmt='.0f', fontsize=10, weight='bold', color="#FF662F", path_effects=TEXT_OUTLINE)
    custom_layout.add_value('SW', 'dew_point_temperature', fmt='.0f', fontsize=10, weight='bold', color="#8FE388", path_effects=TEXT_OUTLINE)
    custom_layout.add_symbol('C', 'cloud_coverage', sky_cover, path_effects=TEXT_OUTLINE)
    stationplot = StationPlot(ax, filtered_metars['longitude'], filtered_metars['latitude'], clip_on=True,
                            transform=ccrs.PlateCarree(), fontsize=10, zorder=12, alpha=1, color='white')
    custom_layout.plot(stationplot, filtered_metars)
except: 
    pass


###################################################################
# RAP MSLP
###################################################################
if raw_data is not None:
    cs = ax.contour(lons, lats, pres_sfc/100, np.arange(904, 1054, 2), colors='black',
                    linewidths=2.0, linestyles='-',
                    transform=ccrs.PlateCarree(), zorder=11)
    plt.clabel(cs, fontsize=8, inline=1, inline_spacing=10, fmt='%i',
               rightside_up=True, use_clabeltext=True)


###################################################################
# RADAR MOSAIC
###################################################################
if radar_data is not None:
    pm = ax.pcolormesh(radar_lon, radar_lat, radar_data,
                  vmin=-32, vmax=95, cmap=rs_expertreflect_cmap, alpha=0.8, zorder=1.3, transform=ccrs.PlateCarree(), shading='auto', rasterized=True)
    radar_time_str = f"{str(radar_time)[11:16]}z"
    # the figure is valid at the mosaic's time
    valid_label = f"{str(radar_time)[0:10]} | {radar_time_str}"
else:
    # nothing to plot, but keep the colorbar so the layout doesn't change
    pm = cm.ScalarMappable(cmap=rs_expertreflect_cmap, norm=Normalize(vmin=-32, vmax=95))
    pm.set_array([])
    radar_time_str = "NO"
    # no mosaic: valid at the script run time
    valid_label = utc_date.strftime("%Y-%m-%d | %H:%Mz")


##################################################################
# LATEST FRONTS BULLETIN
##################################################################
texts, params, geoms, valid_time = plot_bulletin(ax)

##################################################################
# ADD NWS HEADLINES
##################################################################
#add_nws_headlines(ax, wwa_alpha=0.1, sbw_alpha=0.10, linewidth=0.5, zorder=16, legend=True)




#################################
# ADD MAP EXTRAS
#################################
composite_filename = build_filename("staged_figures/regional_surface_analysis/", f"regional_rap_analysis", utc_date)

# labels that depend on RAP (valid_label is set with the radar mosaic above)
if raw_data is not None:
    map_title = "RAP Analysis • Surface"
    rap_subtitle = "RAP MSLP (hPa), "
    rap_footer = f"RAP 13km  •  INIT {valid_date[0:10]} {valid_date[11:-13]}z"
else:
    map_title = "Surface Analysis"
    rap_subtitle = ""
    rap_footer = "NO RAP DATA"

figure_builder(fig, ax,
    title=map_title,
    subtitle=f'{rap_subtitle}Surface Observations, WPC Fronts, MRMS Reflectivity Mosaic (dBz), GOES19 Satellite',
    valid=f"Valid • {valid_label}",
    mappable=pm,
    cbar_title="Reflectivity",
    cbar_units="dBz",
    cbar_ticks=np.arange(-30, 100, 5),
    footer_left=f"{rap_footer}  •  {metar_time[11:16] + 'z' if metar_time else 'NO'} METARs, {valid_time}z WPC Fronts, {radar_time_str} Reflectivity Mosaic, {sat_time_str} {sat_type}",
    footer_right=' ',
    save_path=composite_filename)

plt.close()

elapsed_time = comp_time.time() - st
print(f"############\nSCRIPT FINISHED: time: {comp_time.strftime("%H:%M:%S", comp_time.gmtime(elapsed_time))}\n############")
