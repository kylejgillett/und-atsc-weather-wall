##########################################################
#               TOWN LABEL MAP UTILITY
#  (c) KYLE J GILLETT, UNIVERSITY OF NORTH DAKOTA, 2026
##########################################################
#
# names the largest towns on a cartopy map without letting
# names overlap each other, the map edge, or anything passed
# in `avoid` / `avoid_rects`. given the same map and the same
# avoid inputs, it places the same names in the same spots
# every time. same idea as the
# map inset city names in SounderPy v3.3.1: biggest town
# first, try a few spots around its dot, keep the first that
# fits, and skip it if none do.
#
# town data: GeoNames cities500 (CC BY 4.0, geonames.org),
# trimmed to US + Canada towns of 500+ people
# (utils/geonames_towns/us_ca_towns.csv)


from functools import lru_cache
from pathlib import Path
import sys
import os
import numpy as np
import pandas as pd
import cartopy.crs as ccrs
from matplotlib.font_manager import FontProperties
from matplotlib.patheffects import withStroke


# get script dir
script_dir = os.path.dirname(os.path.abspath(__file__))
# get the parent dir
project_root = os.path.abspath(os.path.join(script_dir, ".."))
if project_root not in sys.path:
    sys.path.append(project_root)
from utils.style import *


TOWNS_CSV = Path(__file__).resolve().parent / "geonames_towns" / "us_ca_towns.csv"
DATA_CRS = ccrs.PlateCarree()



@lru_cache(maxsize=1)
def _read_towns():
    # already sorted biggest to smallest
    return pd.read_csv(TOWNS_CSV, usecols=["name", "lat", "lon", "pop", "admin1"])



def add_town_labels(
    ax,
    max_towns=40,
    min_pop=500,
    state_min_pop=None,
    fontsize=11,
    weight="bold",
    color=TEXT_PRIMARY,
    outline_color="#1A1A18",
    outline_width=3.0,
    dot_size=4,
    label_gap=3,
    min_spacing=40,
    avoid=None,
    avoid_size=22,
    avoid_rects=None,
    zorder=11):
    """
    Name the largest towns on a map.

    ax           a cartopy GeoAxes with its extent already set
    max_towns    most towns to name
    min_pop      skip towns smaller than this
    state_min_pop {state: min_pop} to thin out one state's towns,
                 e.g. {"MN": 2600}
    label_gap    points between a dot and its name
    min_spacing  points two named towns must be apart (thins out
                 suburbs, e.g. West Fargo next to Fargo)
    avoid        (lons, lats) of things to keep names off of,
                 e.g. METAR stations
    avoid_size   the box (points) kept clear around each `avoid`
                 point: a half-width, or (left, right, below,
                 above). a town under one of these boxes, or with
                 no room beside its dot and an `avoid` point within
                 min_spacing (e.g. its airport's METAR), is named
                 just outside that box, without a dot
    avoid_rects  (x0, y0, x1, y1) boxes in axes fractions to keep
                 clear, e.g. a legend drawn in the map

    returns the names that were placed
    """

    fig = ax.figure
    px_per_pt = fig.dpi / 72

    # set_box_aspect only takes hold when drawn, so apply it
    # now to get the map's final pixel box
    ax.apply_aspect()
    x0, y0, x1, y1 = ax.bbox.extents

    # towns inside the map
    west, east, south, north = ax.get_extent(DATA_CRS)
    towns = _read_towns()
    towns = towns[(towns["pop"] >= min_pop) &
                  (towns["lon"] >= west) & (towns["lon"] <= east) &
                  (towns["lat"] >= south) & (towns["lat"] <= north)]
    if state_min_pop:
        towns = towns[towns["pop"] >= towns["admin1"].map(state_min_pop).fillna(min_pop)]
    if towns.empty:
        return []

    # lat/lon -> map projection -> figure pixels
    xy = ax.projection.transform_points(DATA_CRS, towns["lon"].to_numpy(), towns["lat"].to_numpy())
    pixels = ax.transData.transform(xy[:, :2])

    renderer = fig.canvas.get_renderer()
    font = FontProperties(size=fontsize, weight=weight)
    gap = label_gap * px_per_pt
    dot_r = dot_size / 2 * px_per_pt
    spacing = min_spacing * px_per_pt

    overlaps = lambda a, b: a[0] < b[2] and b[0] < a[2] and a[1] < b[3] and b[1] < a[3]
    inside = lambda box: box[0] > x0 + 2 and box[2] < x1 - 2 and box[1] > y0 + 2 and box[3] < y1 - 2

    # boxes names can't go on
    avoid_boxes, avoid_px = [], []
    if avoid is not None:
        left, right, below, above = (np.broadcast_to(avoid_size, 4) * px_per_pt).tolist()
        avoid_xy = ax.projection.transform_points(DATA_CRS, np.asarray(avoid[0], dtype=float), np.asarray(avoid[1], dtype=float))
        for ax_x, ax_y in ax.transData.transform(avoid_xy[:, :2]):
            if np.isfinite(ax_x) and np.isfinite(ax_y):
                avoid_boxes.append((ax_x - left, ax_y - below, ax_x + right, ax_y + above))
                avoid_px.append((ax_x, ax_y))
    taken = list(avoid_boxes)
    for rect in avoid_rects or []:
        if rect is not None:
            (rx0, ry0), (rx1, ry1) = ax.transAxes.transform([rect[:2], rect[2:]])
            taken.append((rx0, ry0, rx1, ry1))

    placed = []
    named_xy = []
    dot_lons, dot_lats = [], []
    for (name, lat, lon), (x, y) in zip(towns[["name", "lat", "lon"]].itertuples(index=False), pixels):
        if len(placed) >= max_towns:
            break
        if not (np.isfinite(x) and np.isfinite(y)):
            continue
        dot = (x - dot_r, y - dot_r, x + dot_r, y + dot_r)
        if not inside(dot) or any(np.hypot(x - nx, y - ny) < spacing for nx, ny in named_xy):
            continue
        # name the town beside its dot. a town under avoid boxes is named off
        # their edge instead, without a dot, and so is a town with no room
        # beside its dot but an avoid point (e.g. its airport) close by
        under = [box for box in avoid_boxes if overlaps(dot, box)]
        if under:
            x0s, y0s, x1s, y1s = zip(*under)
            anchors = [(min(x0s), min(y0s), max(x1s), max(y1s))]
        else:
            anchors = [] if any(overlaps(dot, box) for box in taken) else [dot]
            if avoid_px:
                dist = [np.hypot(x - ax_x, y - ax_y) for ax_x, ax_y in avoid_px]
                if min(dist) < spacing:
                    anchors.append(avoid_boxes[int(np.argmin(dist))])

        w, h, _ = renderer.get_text_width_height_descent(name, font, ismath=False)
        spot = None
        for anchor in anchors:
            left, bottom, right, top = anchor[0] - gap, anchor[1] - gap, anchor[2] + gap, anchor[3] + gap
            # right, left, above, or below the dot (or box)
            options = (((right, y - h / 2, right + w, y + h / 2), (right - x, 0), dict(ha="left", va="center")),
                       ((left - w, y - h / 2, left, y + h / 2), (left - x, 0), dict(ha="right", va="center")),
                       ((x - w / 2, top, x + w / 2, top + h), (0, top - y), dict(ha="center", va="bottom")),
                       ((x - w / 2, bottom - h, x + w / 2, bottom), (0, bottom - y), dict(ha="center", va="top")))
            spot = next(((anchor, *option) for option in options
                         if inside(option[0]) and not any(overlaps(option[0], other) for other in taken)), None)
            if spot:
                break
        if spot is None:
            continue

        anchor, box, offset, align = spot
        ax.annotate(name, (lon, lat), xycoords=DATA_CRS._as_mpl_transform(ax),
                    xytext=(offset[0] / px_per_pt, offset[1] / px_per_pt), textcoords="offset points",
                    fontproperties=font, color=color, zorder=zorder, annotation_clip=False,
                    path_effects=[withStroke(linewidth=outline_width, foreground=outline_color)], **align)
        named_xy.append((x, y))
        placed.append(name)
        if anchor is dot:
            taken += [dot, box]
            dot_lons.append(lon)
            dot_lats.append(lat)
        else:
            taken.append(box)

    # all the dots in one call
    if placed:
        ax.scatter(dot_lons, dot_lats, s=dot_size ** 2, color=color, edgecolors=outline_color, linewidths=0.8,
                   transform=DATA_CRS, zorder=zorder)

    return placed
