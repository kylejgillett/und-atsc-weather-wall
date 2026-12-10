
##########################################################
#               BASIC MAP GENERATION SCRIPT
#  (c) KYLE J GILLETT, UNIVERSITY OF NORTH DAKOTA, 2026
##########################################################


from pathlib import Path
import sys
import os
import numpy as np
import matplotlib.pyplot as plt
import cartopy.crs as ccrs
import cartopy.feature as cfeature
from cartopy.io import img_tiles
from cartopy.io import shapereader
from cartopy.geodesic import Geodesic
from matplotlib.patheffects import withStroke
from metpy.plots import USCOUNTIES
import shapefile
import shapely
import shapely.geometry as sgeom


# get script dir
script_dir = os.path.dirname(os.path.abspath(__file__))
# get the parent dir 
project_root = os.path.abspath(os.path.join(script_dir, ".."))
if project_root not in sys.path:
    sys.path.append(project_root)
from utils.utils import *
from utils.style import *


# prep cached and saved gis data
UTILS_DIR = Path(__file__).resolve().parent
TERRAIN_CACHE = UTILS_DIR / ".cartopy_terrain_cache"
SATELLITE_CACHE = UTILS_DIR / ".cartopy_satellite_cache"
US_PRIMARY_ROADS = (
    UTILS_DIR
    / "tl_2024_us_primaryroads"
    / "tl_2024_us_primaryroads.shp")
ND_ROADS = (
    UTILS_DIR
    / "tl_2024_38_prisecroads"
    / "tl_2024_38_prisecroads.shp")
MN_ROADS = (
    UTILS_DIR
    / "tl_2024_27_prisecroads"
    / "tl_2024_27_prisecroads.shp")



def terrain_tiles():
    TERRAIN_CACHE.mkdir(parents=True, exist_ok=True)
    tiles = img_tiles.GoogleTiles(url="https://server.arcgisonline.com/ArcGIS/rest/services/World_Shaded_Relief/MapServer/tile/{z}/{y}/{x}.jpg", cache=TERRAIN_CACHE)
    return tiles


def _map_bounds(ax, pad=0.5):
    """
    The (west, south, east, north) lat/lon box the map shows,
    padded a little.

    set_box_aspect only takes hold when drawn (and can widen the
    map), so apply it first to get the extent that's shown.
    """
    ax.apply_aspect()
    west, east, south, north = ax.get_extent(DATA_CRS)
    return (max(west - pad, -180), max(south - pad, -90), min(east + pad, 180), min(north + pad, 90))



def _read_shapes(path, bounds, keep=None):
    """
    Read a shapefile's shapes inside a (west, south, east, north)
    box, clipped to it. keep, if given, picks shapes by their
    attributes (a function of the record's dict).

    Only that box is read from the file, and clipping means cartopy
    only projects the part of each shape that's on the map, not a
    whole continent or a whole state's roads. That projecting is
    most of the time it takes to draw a map.
    """
    path = Path(path)
    if not path.exists():
        return []
    reader = shapefile.Reader(str(path))
    try:
        if keep is None:
            shapes = [sgeom.shape(shape.__geo_interface__) for shape in reader.iterShapes(bbox=bounds)]
        else:
            shapes = [sgeom.shape(item.shape.__geo_interface__) for item in reader.iterShapeRecords(bbox=bounds)
                      if keep(item.record.as_dict())]
    finally:
        reader.close()
    clipped = []
    for shape in shapes:
        try:
            shape = shapely.clip_by_rect(shape, *bounds)
        except Exception:
            pass
        if not shape.is_empty:
            clipped.append(shape)
    return clipped



def _natural_earth_shapes(feature, bounds):
    # e.g. cfeature.STATES.with_scale("10m"); cartopy downloads the file the first time
    path = shapereader.natural_earth(resolution=feature.scale, category=feature.category, name=feature.name)
    return _read_shapes(path, bounds)



def _county_shapes(scale, bounds):
    # metpy's county shapefile (downloaded the first time it's used)
    from metpy.cbook import get_test_data
    stem = f"{USCOUNTIES.name}_{scale}"
    for extension in (".cpg", ".dbf", ".prj", ".shx"):
        get_test_data(stem + extension, as_file_obj=False)
    return _read_shapes(get_test_data(stem + ".shp", as_file_obj=False), bounds)



# road tiers by TIGER route type (RTTYP): I = interstate, U = US highway,
# everything else (state, county, local names) is a minor road. major
# roads get a dark casing so they read over satellite imagery and radar
ROAD_TIERS = (
    # (keep,                                     width x, alpha x, casing)
    (lambda r: r.get("RTTYP") not in ("I", "U"), 1.0,     1.0,     False),
    (lambda r: r.get("RTTYP") == "U",            1.8,     1.4,     True),
    (lambda r: r.get("RTTYP") == "I",            2.6,     1.8,     True),
)



def _add_roads(ax, bounds, road_type="primary", color=ROAD_COLOR, linewidth=0.45, alpha=0.30, simplify=0.0005,
               casing_color="#1A1A18"):
    road_files = [ND_ROADS, MN_ROADS] if road_type == "local" else [US_PRIMARY_ROADS]

    # minor roads first, interstates on top
    for tier, (keep, width_x, alpha_x, casing) in enumerate(ROAD_TIERS):
        geometries = []
        for road_file in road_files:
            geometries += _read_shapes(road_file, bounds, keep=keep)
        if not geometries:
            continue

        # TIGER roads have far more points than a map can show, and cartopy
        # projects every one. dropping points closer than ~50 m (well under
        # a pixel) looks the same and draws ~4x faster
        if simplify:
            geometries = list(shapely.simplify(geometries, simplify))

        width = linewidth * width_x
        tier_alpha = min(alpha * alpha_x, 1)
        zorder = 9.5 + tier * 0.02
        if casing:
            ax.add_geometries(geometries, DATA_CRS, facecolor="none", edgecolor=casing_color, linewidth=width + 1.4,
                              alpha=tier_alpha * 0.7, zorder=zorder)
        ax.add_geometries(geometries, DATA_CRS, facecolor="none", edgecolor=color, linewidth=width,
                          alpha=tier_alpha, zorder=zorder + 0.01)



DATA_CRS = ccrs.PlateCarree()
CONUS_EXTENT = (-122, -73, 21, 56)



def map_builder(
    extent=CONUS_EXTENT,
    projection=None,
    figsize=(15, 10),
    dpi=100,  # 1500x1000 px: maps show two-across on the 4K wall (~1080 px each)
    terrain=True,
    terrain_alpha=0.55,
    terrain_zoom=4,
    counties=False,
    county_alpha=0.28,
    county_width=0.40,
    roads=False,
    road_type="primary",
    road_color=ROAD_COLOR,
    road_width=0.45,
    road_alpha=0.30,
    map_scale="50m",
    county_scale="20m",
    satellite=False,
    satellite_zoom=10,
    satellite_alpha=0.8,
    state_color=STATE_COLOR,
    border_color=BORDER_COLOR,
    border_factor=1.0):



    # extent pieces
    west, east, south, north = extent

    # build fig
    fig = plt.figure(figsize=figsize, dpi=dpi, facecolor=FIGURE_BG)

    # set proj
    if projection is None:
        projection = ccrs.LambertConformal(
            central_longitude=(west + east) / 2,
            central_latitude=(south + north) / 2,
            standard_parallels=(30, 60))

    # define map axis area on fig
    MAP_RECT = [0.015, 0.065, 0.895, 0.805]

    # init map axis and add basic features
    ax = fig.add_axes(MAP_RECT, projection=projection,)
    ax.set_extent(extent, crs=DATA_CRS)
    ax.set_box_aspect(0.6)

    # only read and draw the shapes on the map (plus a little)
    bounds = _map_bounds(ax)

    # water is the background, so no ocean layer is needed
    ax.set_facecolor(WATER_COLOR)
    ax.add_geometries(_natural_earth_shapes(cfeature.LAND.with_scale(map_scale), bounds), DATA_CRS, facecolor=LAND_COLOR, edgecolor="none", zorder=0)
    ax.add_geometries(_natural_earth_shapes(cfeature.LAKES.with_scale(map_scale), bounds), DATA_CRS, facecolor=WATER_COLOR, edgecolor="none", zorder=0.1)

    if terrain:
        ax.add_image( terrain_tiles(),terrain_zoom, alpha=terrain_alpha, zorder=0.25)

    if satellite:
        SATELLITE_CACHE.mkdir(parents=True, exist_ok=True)
        satellite_tiles = img_tiles.GoogleTiles(style="satellite", cache=SATELLITE_CACHE,)
        ax.add_image(satellite_tiles, satellite_zoom, alpha=satellite_alpha, zorder=0.25)

    ax.add_geometries(_natural_earth_shapes(cfeature.STATES.with_scale(map_scale), bounds), DATA_CRS, facecolor="none", edgecolor=state_color, linewidth=1.0*border_factor, alpha=0.80, zorder=10)
    ax.add_geometries(_natural_earth_shapes(cfeature.BORDERS.with_scale(map_scale), bounds), DATA_CRS, facecolor="none", edgecolor=border_color, linewidth=1.1*border_factor, alpha=0.88, zorder=10.1)
    ax.add_geometries(_natural_earth_shapes(cfeature.COASTLINE.with_scale(map_scale), bounds), DATA_CRS, facecolor="none",  edgecolor=border_color, linewidth=1.1*border_factor, alpha=0.88, zorder=10.2)

    if counties:
        ax.add_geometries(_county_shapes(county_scale, bounds), DATA_CRS, facecolor="none", edgecolor=COUNTY_COLOR, linewidth=county_width, alpha=county_alpha, zorder=9)

    if roads:
        _add_roads(ax, bounds, road_type=road_type, color=road_color,linewidth=road_width, alpha=road_alpha)

    geo_spine = ax.spines["geo"]

    geo_spine.set_visible(True)
    geo_spine.set_linewidth(2.0)
    geo_spine.set_edgecolor(UND_GREEN)
    geo_spine.set_zorder(20)

    return fig, ax



def project_grid(ax, lons, lats):
    """
    Project a lat/lon grid into the map's projection.
 
    Contouring the projected x/y with transform=ax.projection lets
    matplotlib build contours directly in map space, so cartopy does
    not have to reproject every contour polygon. That reprojection is
    very slow for big domains and patchy fields (e.g. precip type).
    """

    lons = np.asarray(lons)
    lats = np.asarray(lats)

    # 1D model coords -> 2D grid
    if lons.ndim == 1 and lats.ndim == 1:
        lons, lats = np.meshgrid(lons, lats)

    xyz = ax.projection.transform_points(DATA_CRS, lons, lats)

    return xyz[..., 0], xyz[..., 1]



def add_range_rings(ax, lat, lon, ranges_km=(100, 200), color=TEXT_PRIMARY, alpha=0.55, linewidth=1.1,
                    label_bearing=315, fontsize=9, zorder=10.4):
    """
    Dashed range rings (true distance, not lat/lon circles) around a
    radar, a small marker at the radar, and the ring distances
    labeled along label_bearing (degrees from north).

    returns the (x0, y0, x1, y1) boxes, in axes fractions, of the ring
    labels, e.g. to keep town names off of them
    (add_town_labels(avoid_rects=...))
    """
    geod = Geodesic()
    outline = [withStroke(linewidth=2.5, foreground="#1A1A18")]
    artists = []

    for km in ranges_km:
        ring = np.asarray(geod.circle(lon, lat, km * 1000, n_samples=360))
        ring = np.vstack([ring, ring[:1]])
        ax.plot(ring[:, 0], ring[:, 1], transform=DATA_CRS, color=color, alpha=alpha, linewidth=linewidth,
                linestyle=(0, (6, 4)), zorder=zorder)
        label_lon, label_lat = np.asarray(geod.direct((lon, lat), label_bearing, km * 1000))[0, :2]
        artists.append(ax.text(label_lon, label_lat, f"{km} km", transform=DATA_CRS, ha="center", va="center", fontsize=fontsize,
                fontweight="bold", color=color, alpha=0.85, zorder=zorder, path_effects=outline, clip_on=True))

    # radar site
    ax.plot(lon, lat, marker="D", markersize=6, color=color, markeredgecolor="#1A1A18", markeredgewidth=1.0,
            transform=DATA_CRS, zorder=zorder + 0.1)

    renderer = ax.figure.canvas.get_renderer()
    to_axes = ax.transAxes.inverted()
    return [tuple(to_axes.transform(artist.get_window_extent(renderer)).ravel()) for artist in artists]
