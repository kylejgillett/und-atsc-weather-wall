##########################################
# A SCRIPT TO LOAD RAP ANALYSIS AND
# RAP REANALYSIS DATASETS FOR BASIC
# MAP ANALYSIS
#
# analysis() pulls the latest RAP from
# AWS, falling back to NOMADS and then
# THREDDS. reanalysis() uses NCEI THREDDS.
#
# To use: import pull_rap_data
# then call pull_rap_data.analysis() or
# pull_rap_data.reanalysis()
#
#
# (C) Kyle J Gillett 2024
##########################################

import warnings
warnings.filterwarnings("ignore")

# IMPORTS
import re
import sys
import tempfile
import time as comp_time
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime, timedelta, timezone

import eccodes
import metpy.xarray
import numpy as np
import pyproj
import requests
from siphon.catalog import TDSCatalog
from siphon.ncss import NCSS

from xarray.backends import NetCDF4DataStore
import xarray as xr


# RAP DATA URLs
# AWS is tried first, NOMADS second. Both post the same
# file within about a minute of each other.

SOURCES = {
    "AWS": "https://noaa-rap-pds.s3.amazonaws.com",
    "NOMADS": "https://nomads.ncep.noaa.gov/pub/data/nccf/com/rap/prod"}


# MIXED-LAYER CAPE/CIN DEPTH (Pa above ground)
# RAP also carries 18000 and 25500 (most unstable). The build
# scripts read this depth back from the data to label the maps.

ML_LAYER_PA = 9000


# GRIB MESSAGES THE BUILD SCRIPTS USE
# Matched against the lines of the RAP .idx file.

WANTED_FIELDS = re.compile(
    r":(HGT|TMP|RH|UGRD|VGRD):\d+ mb:"
    r"|:MSLMA:mean sea level:"
    r"|:PRES:surface:"
    r"|:(CAPE|CIN):surface:"
    r"|:(TMP|RH):2 m above ground:"
    r"|:(UGRD|VGRD):10 m above ground:"
    rf"|:(CAPE|CIN):{ML_LAYER_PA // 100}-0 mb above ground:"
    r"|:HLCY:(1000|3000)-0 m above ground:"
    r"|:(USTM|VSTM):0-6000 m above ground:")



def _rap_url(source, cycle):
    """
    Build the URL of the RAP 13 km (grid 130) analysis file for one cycle.
    """

    return f"{SOURCES[source]}/rap.{cycle:%Y%m%d}/rap.t{cycle:%H}z.awp130pgrbf00.grib2"




def _find_latest_rap_cycle(max_lookback=4):
    """
    Find the newest RAP cycle whose analysis file is posted
    on any source.

    Returns (cycle, name of the first source that has it).
    """

    now = datetime.now(timezone.utc).replace(minute=0, second=0, microsecond=0)

    # The current-hour cycle is checked too. RAP analyses post
    # about 80 minutes after the hour, so it is rarely there.
    for lag in range(0, max_lookback + 1):

        cycle = now - timedelta(hours=lag)

        for source in SOURCES:
            try:
                response = requests.head(_rap_url(source, cycle) + ".idx", timeout=10)
                if response.status_code == 200:
                    return cycle, source
            except requests.RequestException:
                continue

    raise RuntimeError(f"RAP CYCLE SEARCH FAILED -- No RAP analysis found during the previous {max_lookback} hours.")




def _wanted_byte_ranges(url):
    """
    Read the RAP .idx file and build the byte ranges that
    cover only the WANTED_FIELDS messages.

    Neighbouring messages are merged into one range so
    there are fewer requests.
    """

    response = requests.get(url + ".idx", timeout=10)
    response.raise_for_status()
    lines = response.text.strip().splitlines()

    # U/V winds share one GRIB message, so several .idx lines
    # can point at the same byte offset.
    offsets = sorted({int(line.split(":")[1]) for line in lines})
    message_end = {start: next_start - 1 for start, next_start in zip(offsets, offsets[1:])}

    starts = sorted({int(line.split(":")[1]) for line in lines if WANTED_FIELDS.search(line)})

    ranges = []
    for start in starts:
        end = message_end.get(start, "")   # the last message runs to the end of the file
        if ranges and ranges[-1][1] == start - 1:
            ranges[-1] = (ranges[-1][0], end)
        else:
            ranges.append((start, end))

    return ranges




def _get_byte_range(url, byte_range, attempts=3):
    """
    Download one byte range, retrying a few times.
    """

    start, end = byte_range

    for attempt in range(attempts):
        try:
            response = requests.get(url, headers={"Range": f"bytes={start}-{end}"}, timeout=(10, 60))
            response.raise_for_status()

            # A server that ignores Range sends the whole file with a 200
            if response.status_code != 206:
                raise IOError(f"server ignored the byte range (HTTP {response.status_code})")

            return response.content

        except Exception:
            if attempt == attempts - 1:
                raise
            comp_time.sleep(1 + attempt)




def _download_rap_messages(cycle, first_source):
    """
    Download only the needed GRIB messages (about 9 MB) with
    parallel byte-range requests. If a source fails, the next
    source is tried.

    Returns (GRIB bytes, source name).
    """

    sources = [first_source] + [source for source in SOURCES if source != first_source]

    for source in sources:

        url = _rap_url(source, cycle)

        try:
            ranges = _wanted_byte_ranges(url)
            with ThreadPoolExecutor(max_workers=8) as pool:
                chunks = list(pool.map(_get_byte_range, [url] * len(ranges), ranges))
            return b"".join(chunks), source

        except Exception as e:
            print(f"    RAP DOWNLOAD FROM {source} FAILED -- {e}")

    raise RuntimeError("RAP DOWNLOAD FAILED -- AWS and NOMADS both failed")




def _read_rap_grib(grib_bytes):
    """
    Decode every GRIB message in one pass.

    Returns
    -------
    fields
        dict of {(shortName, typeOfLevel, level): 2-D array}

    grid
        dict of grid-definition keys, valid time, and the
        2-D latitude / longitude arrays
    """

    # RAP packs U and V winds into one GRIB message. Without
    # multi-field support eccodes silently skips the V fields.
    eccodes.codes_grib_multi_support_on()

    fields = {}
    grid = None

    # eccodes reads from a real file; this one is deleted on close
    with tempfile.TemporaryFile() as f:
        f.write(grib_bytes)
        f.seek(0)

        while True:
            handle = eccodes.codes_grib_new_from_file(f)
            if handle is None:
                break

            try:
                key = (eccodes.codes_get(handle, "shortName"),
                       eccodes.codes_get(handle, "typeOfLevel"),
                       eccodes.codes_get(handle, "level"))

                ny = eccodes.codes_get(handle, "Ny")
                nx = eccodes.codes_get(handle, "Nx")
                fields[key] = eccodes.codes_get_values(handle).reshape(ny, nx).astype(np.float32)

                # The grid is the same for every message, so read it once
                if grid is None:
                    grid = {}
                    for grid_key in ("Latin1InDegrees", "Latin2InDegrees", "LoVInDegrees", "LaDInDegrees",
                                     "latitudeOfFirstGridPointInDegrees", "longitudeOfFirstGridPointInDegrees",
                                     "DxInMetres", "DyInMetres", "validityDate", "validityTime"):
                        grid[grid_key] = eccodes.codes_get(handle, grid_key)

                    grid["lat"] = eccodes.codes_get_array(handle, "latitudes").reshape(ny, nx)
                    grid["lon"] = eccodes.codes_get_array(handle, "longitudes").reshape(ny, nx)

            finally:
                eccodes.codes_release(handle)

    eccodes.codes_grib_multi_support_off()

    return fields, grid




def _projection_coords(grid):
    """
    Build the Lambert conformal x / y coordinates (m) and the
    CF grid mapping from the GRIB grid definition.
    """

    crs = pyproj.CRS.from_cf({
        "grid_mapping_name": "lambert_conformal_conic",
        "standard_parallel": [grid["Latin1InDegrees"], grid["Latin2InDegrees"]],
        "longitude_of_central_meridian": grid["LoVInDegrees"],
        "latitude_of_projection_origin": grid["LaDInDegrees"],
        "earth_radius": 6371229.0})

    x0, y0 = pyproj.Proj(crs)(grid["longitudeOfFirstGridPointInDegrees"],
                              grid["latitudeOfFirstGridPointInDegrees"])

    ny, nx = grid["lat"].shape
    x = x0 + np.arange(nx) * grid["DxInMetres"]
    y = y0 + np.arange(ny) * grid["DyInMetres"]

    return x, y, crs.to_cf()




def _subset_slices(lat, lon, center_lat, center_lon, box_size):
    """
    Find the index-space rectangle that covers center +/- box_size
    degrees, padded by one grid point (the same idea as an NCSS
    lonlat_box request). box_size=None keeps the full grid.
    """

    if box_size is None:
        return slice(None), slice(None)

    inside = ((abs(lat - center_lat) <= box_size) & (abs(lon - center_lon) <= box_size))
    rows, cols = np.where(inside)

    if rows.size == 0:
        raise ValueError("RAP SUBSET FAILED -- the requested box does not overlap the RAP grid")

    ny, nx = lat.shape
    row_slice = slice(max(rows.min() - 1, 0), min(rows.max() + 2, ny))
    col_slice = slice(max(cols.min() - 1, 0), min(cols.max() + 2, nx))

    return row_slice, col_slice




def _build_rap_dataset(grib_bytes, center_lat, center_lon, box_size):
    """
    Decode the RAP GRIB messages and arrange them like the THREDDS
    NCSS dataset: same variable names, dims, coords, and units.
    """

    fields, grid = _read_rap_grib(grib_bytes)


    # =====================================================
    # GRID + SUBSET
    # =====================================================
    lat_full = grid["lat"]
    lon_full = ((grid["lon"] + 180.0) % 360.0) - 180.0
    rows, cols = _subset_slices(lat_full, lon_full, center_lat, center_lon, box_size)

    x, y, grid_mapping = _projection_coords(grid)
    x, y = x[cols], y[rows]
    lat, lon = lat_full[rows, cols], lon_full[rows, cols]

    valid_time = datetime.strptime(f"{grid['validityDate']}{grid['validityTime']:04d}", "%Y%m%d%H%M")
    valid_time = np.datetime64(valid_time, "ns")


    # =====================================================
    # FIELD HELPERS
    # =====================================================
    def get(short_name, level_type, level):
        key = (short_name, level_type, level)
        if key not in fields:
            raise KeyError(f"RAP FIELD MISSING -- {short_name} / {level_type} / {level}")
        return fields[key][rows, cols]

    # THREDDS orders isobaric levels ascending in Pa (100 hPa ... 1000 hPa)
    levels = sorted({key[2] for key in fields if key[0] == "t" and key[1] == "isobaricInhPa"})

    def isobaric(short_name):
        # (time, isobaric, y, x)
        return np.stack([get(short_name, "isobaricInhPa", level) for level in levels])[None]

    def surface(field):
        # (time, y, x)
        return field[None]

    def single_level(field):
        # (time, level, y, x)
        return field[None, None]


    # =====================================================
    # VARIABLES (THREDDS NAMES)
    # =====================================================
    data_vars = {

        # -------------------------------------------------
        # SURFACE
        # -------------------------------------------------
        "MSLP_MAPS_System_Reduction_msl": (("time", "y", "x"), surface(get("mslma", "meanSea", 0)), {"units": "Pa"}),
        "Pressure_surface": (("time", "y", "x"), surface(get("sp", "surface", 0)), {"units": "Pa"}),
        "Convective_available_potential_energy_surface": (("time", "y", "x"), surface(get("cape", "surface", 0)), {"units": "J/kg"}),
        "Convective_inhibition_surface": (("time", "y", "x"), surface(get("cin", "surface", 0)), {"units": "J/kg"}),

        # -------------------------------------------------
        # ISOBARIC
        # -------------------------------------------------
        "Geopotential_height_isobaric": (("time", "isobaric", "y", "x"), isobaric("gh"), {"units": "gpm"}),
        "Temperature_isobaric": (("time", "isobaric", "y", "x"), isobaric("t"), {"units": "K"}),
        "Relative_humidity_isobaric": (("time", "isobaric", "y", "x"), isobaric("r"), {"units": "%"}),
        "u-component_of_wind_isobaric": (("time", "isobaric", "y", "x"), isobaric("u"), {"units": "m/s"}),
        "v-component_of_wind_isobaric": (("time", "isobaric", "y", "x"), isobaric("v"), {"units": "m/s"}),

        # -------------------------------------------------
        # 2 M + 10 M
        # -------------------------------------------------
        "Temperature_height_above_ground": (("time", "height_above_ground1", "y", "x"), single_level(get("2t", "heightAboveGround", 2)), {"units": "K"}),
        "Relative_humidity_height_above_ground": (("time", "height_above_ground1", "y", "x"), single_level(get("2r", "heightAboveGround", 2)), {"units": "%"}),
        "u-component_of_wind_height_above_ground": (("time", "height_above_ground", "y", "x"), single_level(get("10u", "heightAboveGround", 10)), {"units": "m/s"}),
        "v-component_of_wind_height_above_ground": (("time", "height_above_ground", "y", "x"), single_level(get("10v", "heightAboveGround", 10)), {"units": "m/s"}),

        # -------------------------------------------------
        # MIXED-LAYER CAPE / CIN
        # -------------------------------------------------
        "Convective_available_potential_energy_pressure_difference_layer": (("time", "pressure_difference_layer", "y", "x"), single_level(get("cape", "pressureFromGroundLayer", ML_LAYER_PA)), {"units": "J/kg"}),
        "Convective_inhibition_pressure_difference_layer": (("time", "pressure_difference_layer", "y", "x"), single_level(get("cin", "pressureFromGroundLayer", ML_LAYER_PA)), {"units": "J/kg"}),

        # -------------------------------------------------
        # SRH + STORM MOTION
        # -------------------------------------------------
        "Storm_relative_helicity_height_above_ground_layer": (("time", "height_above_ground_layer1", "y", "x"),
                                                               np.stack([get("hlcy", "heightAboveGroundLayer", 1000),
                                                                         get("hlcy", "heightAboveGroundLayer", 3000)])[None], {"units": "m2/s2"}),
        "U-Component_Storm_Motion_height_above_ground_layer": (("time", "height_above_ground_layer", "y", "x"), single_level(get("ustm", "heightAboveGroundLayer", 0)), {"units": "m/s"}),
        "V-Component_Storm_Motion_height_above_ground_layer": (("time", "height_above_ground_layer", "y", "x"), single_level(get("vstm", "heightAboveGroundLayer", 0)), {"units": "m/s"})}

    grid_mapping_name = "LambertConformal_Projection"
    for _, _, attrs in data_vars.values():
        attrs["grid_mapping"] = grid_mapping_name


    # =====================================================
    # COORDINATES
    # =====================================================
    # Layer coordinates hold the layer midpoint, like THREDDS
    # (e.g. 90-0 hPa -> 4500 Pa, 0-1000 m -> 500 m).
    coords = {
        "time": ("time", [valid_time]),
        "reftime": valid_time,
        "isobaric": ("isobaric", np.array(levels, dtype=float) * 100.0, {"units": "Pa"}),
        "height_above_ground": ("height_above_ground", [10.0], {"units": "m"}),
        "height_above_ground1": ("height_above_ground1", [2.0], {"units": "m"}),
        "height_above_ground_layer": ("height_above_ground_layer", [3000.0], {"units": "m"}),
        "height_above_ground_layer1": ("height_above_ground_layer1", [500.0, 1500.0], {"units": "m"}),
        "pressure_difference_layer": ("pressure_difference_layer", [ML_LAYER_PA / 2.0], {"units": "Pa"}),
        "y": ("y", y, {"units": "m", "standard_name": "projection_y_coordinate"}),
        "x": ("x", x, {"units": "m", "standard_name": "projection_x_coordinate"}),
        "lat": (("y", "x"), lat, {"units": "degrees_north"}),
        "lon": (("y", "x"), lon, {"units": "degrees_east"})}


    # =====================================================
    # FINAL DATASET
    # =====================================================
    rap_data = xr.Dataset(data_vars, coords=coords)
    rap_data[grid_mapping_name] = xr.DataArray(0, attrs=grid_mapping)

    return rap_data.metpy.parse_cf()


### RAP ANALYSIS ###
#########################################################################################################
def analysis(center_lat=37.86, center_lon=-98.61, box_size=50, cycle=None):
    """
    Load the latest RAP 13 km analysis, subset to center +/- box_size
    degrees (box_size=None returns the full grid).

    Sources are tried in order: AWS, NOMADS, then THREDDS. Raises
    RuntimeError if all of them fail, so the build scripts can
    still plot the parts of a figure that do not need RAP.

    cycle can be set to a datetime to load a specific analysis
    hour from AWS / NOMADS.
    """

    st = comp_time.time()

    print('    ACCESSING RAP DATA')

    # =====================================================
    # AWS / NOMADS
    # =====================================================
    try:
        raw_data = _aws_analysis(center_lat, center_lon, box_size, cycle)

    # =====================================================
    # THREDDS FALLBACK
    # =====================================================
    except Exception as e:
        print(f'    RAP FROM AWS / NOMADS FAILED -- {e} -- TRYING THREDDS')

        try:
            raw_data = _thredds_analysis(center_lat, center_lon, 50 if box_size is None else box_size)
            print('    RAP SOURCE: THREDDS')
        except Exception as e:
            raise RuntimeError(f"AWS, NOMADS, and THREDDS all failed ({e})") from e

    elapsed_time = comp_time.time() - st
    print('    RAP DATA LOADED.....Time elapsed:', comp_time.strftime("%H:%M:%S", comp_time.gmtime(elapsed_time)))

    return raw_data
#########################################################################################################



### RAP ANALYSIS: AWS / NOMADS ###
#########################################################################################################
def _aws_analysis(center_lat, center_lon, box_size, cycle=None):
    """
    Download the RAP analysis from AWS (or NOMADS) and arrange it
    like the THREDDS NCSS dataset.
    """

    if cycle is None:
        cycle, first_source = _find_latest_rap_cycle()
    else:
        first_source = "AWS"

    grib_bytes, source = _download_rap_messages(cycle, first_source)
    print(f'    RAP CYCLE: {cycle:%Y-%m-%d %HZ} FROM {source}')

    return _build_rap_dataset(grib_bytes, center_lat, center_lon, box_size)
#########################################################################################################



### RAP ANALYSIS: THREDDS FALLBACK ###
#########################################################################################################
def _thredds_analysis(center_lat=37.86, center_lon=-98.61, box_size=50):
    """
    Load the latest RAP 13 km analysis from the UCAR THREDDS server
    (NCSS subset). Used only when AWS and NOMADS both fail.
    """

    print('    ACCESSING RAP DATA FROM THREDDS')

    # define dataset URL & try to access it to make sure it works
    url = 'http://thredds.ucar.edu/thredds/catalog/grib/NCEP/RAP/CONUS_13km/latest.xml'
    #url = 'http://thredds.ucar.edu/thredds/catalog/grib/NCEP/HRRR/CONUS_2p5km_ANA/latest.xml'
    #url = 'https://thredds.ucar.edu/thredds/ncss/grid/grib/NCEP/RAP/CONUS_13km/RR_CONUS_13km_20250315_1800.grib2'
    try:
        cat = TDSCatalog(url)
    except Exception as e:
        raise RuntimeError(
            "NCSS URL FAILED -- THIS HAPPENS WHEN A BAD REQUEST IS MADE. RAP Analysis data may not be available at this time.") from e

    # set up TDS query
    latest_ds = list(cat.datasets.values())[0]
    ncss = NCSS(latest_ds.access_urls['NetcdfSubset'])
    query = ncss.query()
    # Find start time
    start_time = ncss.metadata.time_span['begin']
    fcst_date = datetime.strptime(start_time, '%Y-%m-%dT%H:%M:%SZ')
    # Subset data by time
    query.time(fcst_date).accept('netcdf4')
    # Subsets data by variables
    query.variables('MSLP_MAPS_System_Reduction_msl',
                    'Pressure_surface',
                    'Geopotential_height_isobaric',
                    'Temperature_isobaric',
                    'Relative_humidity_isobaric',
                    'Temperature_height_above_ground',
                    'Relative_humidity_height_above_ground',
                    'u-component_of_wind_height_above_ground', 'v-component_of_wind_height_above_ground',
                    'u-component_of_wind_isobaric', 'v-component_of_wind_isobaric',
                    'Convective_available_potential_energy_surface',
                    'Convective_inhibition_surface',
                    'Convective_available_potential_energy_pressure_difference_layer',
                    'Convective_inhibition_pressure_difference_layer',
                    'Storm_relative_helicity_height_above_ground_layer',
                    'U-Component_Storm_Motion_height_above_ground_layer',
                    'V-Component_Storm_Motion_height_above_ground_layer').add_lonlat()

    # Subset data by lat-lon domain
    query.lonlat_box(north=center_lat+box_size, west=center_lon-box_size, east=center_lon+box_size, south=center_lat-box_size)

    # Gets data
    ncss_data = ncss.get_data(query)

    raw_data = xr.open_dataset(NetCDF4DataStore(ncss_data)).metpy.parse_cf()

    return raw_data


#########################################################################################################


### RAP REANALYSIS ###
#########################################################################################################
def reanalysis(year, month, day, hour, center_lat, center_lon, box_size):
    st = comp_time.time()

    print(f'    ACCESSING RAP DATA')

    # create dict of RAP-data urls for the different versions of RAP and RUC from NCEI
    urls = {
        #'RAP_cust': 'https://thredds.ucar.edu/thredds/ncss/grid/grib/NCEP/RAP/CONUS_13km/RR_CONUS_13km_20250315_1800.grib2',
        'RAP_13km': 'https://www.ncei.noaa.gov/thredds/ncss/model-rap130/' + str(year) + str(month) + '/' + str(
            year) + str(month) + str(day) + '/rap_130_' + str(year) + str(month) + str(day) + '_' + str(
            hour) + '00_000.grb2',
        'RAP_13km_old': 'https://www.ncdc.noaa.gov/thredds/ncss/model-rap130-old/' + str(year) + str(month) + '/' + str(
            year) + str(month) + str(day) + '/rap_130_' + str(year) + str(month) + str(day) + '_' + str(
            hour) + '00_000.grb2',

        'RAP_13km_anl': 'https://www.ncei.noaa.gov/thredds/ncss/model-rap130anl/' + str(year) + str(month) + '/' + str(
            year) + str(month) + str(day) + '/rap_130_' + str(year) + str(month) + str(day) + '_' + str(
            hour) + '00_000.grb2',
        'RAP_13km_anl_old': 'https://www.ncdc.noaa.gov/thredds/ncss/model-rap130anl-old/' + str(year) + str(
            month) + '/' + str(year) + str(month) + str(day) + '/rap_130_' + str(year) + str(month) + str(
            day) + '_' + str(hour) + '00_000.grb2',

        'RAP_25km': 'https://www.ncei.noaa.gov/thredds/ncss/model-rap252/' + str(year) + str(month) + '/' + str(
            year) + str(month) + str(day) + '/rap_252_' + str(year) + str(month) + str(day) + '_' + str(
            hour) + '00_000.grb2',
        'RAP_25km_old': 'https://www.ncei.noaa.gov/thredds/ncss/model-rap252-old/' + str(year) + str(month) + '/' + str(
            year) + str(month) + str(day) + '/rap_252_' + str(year) + str(month) + str(day) + '_' + str(
            hour) + '00_000.grb2',

        'RAP_25km_anl': 'https://www.ncei.noaa.gov/thredds/ncss/model-rap252anl/' + str(year) + str(month) + '/' + str(
            year) + str(month) + str(day) + '/rap_252_' + str(year) + str(month) + str(day) + '_' + str(
            hour) + '00_000.grb2',
        'RAP_25km_anl_old': 'https://www.ncei.noaa.gov/thredds/ncss/model-rap252anl-old/' + str(year) + str(
            month) + '/' + str(year) + str(month) + str(day) + '/rap_252_' + str(year) + str(month) + str(
            day) + '_' + str(hour) + '00_000.grb2',

        'RUC_13km': 'https://www.ncei.noaa.gov/thredds/ncss/model-ruc130anl/' + str(year) + str(month) + '/' + str(
            year) + str(month) + str(day) + '/ruc2anl_130_' + str(year) + str(month) + str(day) + '_' + str(
            hour) + '00_000.grb2',
        'RUC_13km_old': 'https://www.ncei.noaa.gov/thredds/ncss/model-ruc130anl-old/' + str(year) + str(
            month) + '/' + str(year) + str(month) + str(day) + '/ruc2anl_130_' + str(year) + str(month) + str(
            day) + '_' + str(hour) + '00_000.grb2',

        'RUC_25km': 'https://www.ncei.noaa.gov/thredds/ncss/model-ruc252anl/' + str(year) + str(month) + '/' + str(
            year) + str(month) + str(day) + '/ruc2anl_252_' + str(year) + str(month) + str(day) + '_' + str(
            hour) + '00_000.grb',
        'RUC_25km_old': 'https://www.ncei.noaa.gov/thredds/ncss/model-ruc252anl/' + str(year) + str(month) + '/' + str(
            year) + str(month) + str(day) + '/ruc2anl_252_' + str(year) + str(month) + str(day) + '_' + str(
            hour) + '00_000.grb'
    }

    # create a simple test for each URL, use the first one that works
    try:
        for url, key in zip(urls.values(), urls.keys()):
            try:
                NCSS(url)
                print(f'> DATASET USED: {key}')
                url_to_use = url
                source = str(key)[0:3]
                break
            except:
                pass
    except:
        pass
    try:
        ncss = NCSS(url_to_use)
    except:
        warnings.filterwarnings("ignore")
        sys.exit(
            'NCSS URL FAILED -- THIS HAPPENS WHEN A BAD REQUEST IS MADE.\n> CHECK TO MAKE SURE YOU ENTERED THE CORRECT DATES.\n> NOTE: DATA IS NOT AVAILIABLE FOR EVERY DATE\n> THIS CATALOG OFTEN EXPERIENCES MISSING DATA/OUTAGES\n> MAKE SURE DATES ARE STRINGS -- MONTH, DAY AND HOUR MUST BE TWO DIGITS (EX: 18, 06, 00)')
        pass

    # set up TDS query
    #query = ncss.query().accept('netcdf4').add_lonlat()
    #query = ncss.query().time(datetime(int(year), int(month), int(day), int(hour))).accept('netcdf4').add_lonlat()
    query = ncss.query().time(datetime(int(year), int(month), int(day), int(hour))).accept('netcdf').add_lonlat()
    # subset data by variable names for RAP & RUC (of course they have to be different)
    # query.variables('MSLP_MAPS_System_Reduction_msl',
    #                 'Pressure_surface',
    #                 'Geopotential_height_isobaric',
    #                 'Temperature_isobaric',
    #                 'Relative_humidity_isobaric',
    #                 'Temperature_height_above_ground',
    #                 'Relative_humidity_height_above_ground',
    #                 'u-component_of_wind_height_above_ground', 'v-component_of_wind_height_above_ground',
    #                 'u-component_of_wind_isobaric', 'v-component_of_wind_isobaric',
    #                 'Convective_available_potential_energy_surface',
    #                 'Storm_relative_helicity_height_above_ground_layer',
    #                 'U-Component_Storm_Motion_height_above_ground_layer',
    #                 'V-Component_Storm_Motion_height_above_ground_layer')
    if source in ['rap', 'RAP']:
            query.variables('MSLP_MAPS_System_Reduction_msl', 'Pressure_surface',
                            'Geopotential_height_isobaric', 'Geopotential_height_surface',
                            'Temperature_isobaric', 'Temperature_height_above_ground',
                            'Relative_humidity_isobaric', 'Relative_humidity_height_above_ground',
                            'Dewpoint_temperature_height_above_ground',
                            'Pseudo-adiabatic_potential_temperature_or_equivalent_potential_temperature_surface',
                            'u-component_of_wind_height_above_ground', 'v-component_of_wind_height_above_ground',
                            'u-component_of_wind_isobaric', 'v-component_of_wind_isobaric',
                            'Convective_available_potential_energy_surface',
                            # 'Convective_Available_Potential_Energy_surface',
                            'Vertical_velocity_pressure_isobaric',
                            'Categorical_Freezing_Rain_surface', 'Categorical_Ice_Pellets_surface',
                            'Categorical_Rain_surface', 'Categorical_Snow_surface',
                            'Composite_reflectivity_entire_atmosphere', 'Lightning_surface')

    else:
        query.variables('MSLP_MAPS_System_Reduction_msl',
                        'Pressure_surface',
                        'Geopotential_height_isobaric',
                        'Temperature_isobaric',
                        'Relative_humidity_isobaric',
                        'Temperature_height_above_ground',
                        'Relative_humidity_height_above_ground',
                        'u-component_of_wind_height_above_ground', 'v-component_of_wind_height_above_ground',
                        'u-component_of_wind_isobaric', 'v-component_of_wind_isobaric',
                        'Convective_available_potential_energy_surface',
                        'Storm_relative_helicity_height_above_ground_layer',
                        'U-Component_Storm_Motion_height_above_ground_layer',
                        'V-Component_Storm_Motion_height_above_ground_layer').add_lonlat()

    # subset data by requested domain
    # query.lonlat_box(center_lat+box_size, center_lat-box_size,
    #                  center_lon+box_size, center_lon-box_size)

    query.lonlat_box(north=58.415, west=-139.970, east=-57.269, south=16.209)

    # laod the data from TDS
    #raw_data = data.get_data(query)
    ncss_data = ncss.get_data(query)
    raw_data = xr.open_dataset(NetCDF4DataStore(ncss_data)).metpy.parse_cf()


    elapsed_time = comp_time.time() - st
    print('    RAP DATA LOADED.....Time elapsed:', comp_time.strftime("%H:%M:%S", comp_time.gmtime(elapsed_time)))
    return raw_data
#########################################################################################################