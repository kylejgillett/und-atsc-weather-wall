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
# (utils/geonames_towns/us_ca_towns.csv). smaller towns asked for by
# name are added by hand in utils/geonames_towns/extra_towns.csv
# (lat/lon from OpenStreetMap, pop left at 0 so only a hand-picked
# list ever names them)


from functools import lru_cache
from pathlib import Path
import sys
import os
import numpy as np
import pandas as pd
import cartopy.crs as ccrs
from matplotlib.font_manager import FontProperties
from matplotlib.text import Text
from matplotlib.patheffects import withStroke


# get script dir
script_dir = os.path.dirname(os.path.abspath(__file__))
# get the parent dir
project_root = os.path.abspath(os.path.join(script_dir, ".."))
if project_root not in sys.path:
    sys.path.append(project_root)
from utils.style import *


TOWNS_CSV = Path(__file__).resolve().parent / "geonames_towns" / "us_ca_towns.csv"
EXTRA_TOWNS_CSV = Path(__file__).resolve().parent / "geonames_towns" / "extra_towns.csv"
DATA_CRS = ccrs.PlateCarree()

# GeoNames stores Canadian provinces as codes, so "Winkler, MB" can be
# written instead of "Winkler, 03"
PROVINCE_CODES = {"AB": "01", "BC": "02", "MB": "03", "NB": "04", "NL": "05", "NS": "07",
                  "ON": "08", "PE": "09", "QC": "10", "SK": "11", "YT": "12", "NT": "13", "NU": "14"}



@lru_cache(maxsize=1)
def _read_towns():
    # biggest to smallest, hand-added towns (pop 0) last
    cols = ["name", "lat", "lon", "pop", "admin1"]
    towns = pd.read_csv(TOWNS_CSV, usecols=cols)
    if EXTRA_TOWNS_CSV.exists():
        towns = pd.concat([towns, pd.read_csv(EXTRA_TOWNS_CSV, usecols=cols)], ignore_index=True)
    return towns



def _pick_towns(towns, names):
    # the listed towns, in list order. "Name, ST" or just "Name"
    # (the biggest town of that name on the map)
    picked, missing = [], []
    for entry in names:
        name, _, state = (part.strip() for part in entry.partition(","))
        match = towns[towns["name"].str.lower() == name.lower()]
        if state:
            match = match[match["admin1"] == PROVINCE_CODES.get(state.upper(), state.upper())]
        if match.empty:
            missing.append(entry)
        else:
            picked.append(match.index[0])
    if missing:
        print(f"    TOWN LABELS: NOT ON THE MAP OR NOT FOUND: {', '.join(missing)}")
    return towns.loc[list(dict.fromkeys(picked))]



def add_town_labels(
    ax,
    towns=None,
    minor_towns=None,
    max_towns=40,
    min_pop=500,
    state_min_pop=None,
    fontsize=11,
    weight="bold",
    style="normal",
    upper=False,
    color=TEXT_PRIMARY,
    outline_color="#1A1A18",
    outline_width=3.0,
    outline_alpha=1,
    dot_size=4,
    minor_style=None,
    label_gap=3,
    min_spacing=40,
    avoid=None,
    avoid_size=22,
    avoid_rects=None,
    over_rects=None,
    overrides=None,
    zorder=11):
    """
    Name the largest towns on a map.

    ax           a cartopy GeoAxes with its extent already set
    towns        names to show instead of picking the biggest
                 towns, e.g. ["Fargo, ND", "Winkler, MB"]. tried in
                 list order (earlier ones win a crowded spot), and
                 max_towns, min_pop and state_min_pop are ignored,
                 and so is min_spacing between towns. a town that
                 can't fit without overlapping something is still
                 skipped
    minor_towns  more names, drawn in `minor_style` and placed
                 after every town in `towns`, so they only take
                 the room the major towns leave
    fontsize, weight, style, upper, color, outline_color,
    outline_width, outline_alpha, dot_size
                 how the (major) names and dots look. upper=True
                 writes names in capitals. outline_alpha below 1
                 gives a soft halo instead of a hard outline
    minor_style  changes from the major look for minor towns, e.g.
                 {"fontsize": 9, "alpha": 0.7}. any of the keys
                 above, plus "alpha" (default 1)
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
    over_rects   names ("Name, ST" or "Name", as in `towns`) that
                 may go under avoid_rects anyway, e.g. towns in a
                 legend's corner when the legend draws over them
    overrides    {"Name, ST": {...}} for single towns:
                 "text"      what to write instead of the name, e.g.
                             "Grand\nForks" for two lines
                 "position"  the spot tried first: right, left, above,
                             below, upper right, upper left, lower
                             right or lower left. it's taken against
                             the town's METAR box when one is close
                             by (else its dot); if it's blocked, the
                             usual spots are tried
                 "nudge"     (right, up) points to move the name after
                             it's placed, e.g. (0, -10) to tuck it
                             closer to its METAR. it isn't checked
                             for overlaps, so keep it small

    returns the names that were placed
    """

    fig = ax.figure
    px_per_pt = fig.dpi / 72

    # set_box_aspect only takes hold when drawn, so apply it
    # now to get the map's final pixel box
    ax.apply_aspect()
    x0, y0, x1, y1 = ax.bbox.extents

    # how each tier looks
    major = dict(fontsize=fontsize, weight=weight, style=style, color=color, outline_color=outline_color,
                 outline_width=outline_width, outline_alpha=outline_alpha, dot_size=dot_size, alpha=1, upper=upper)
    tiers = {"major": major, "minor": {**major, **(minor_style or {})}}

    # towns inside the map, with the tier each is drawn in
    west, east, south, north = ax.get_extent(DATA_CRS)
    manual = towns is not None or minor_towns is not None
    all_towns = _read_towns()
    all_towns = all_towns[(all_towns["lon"] >= west) & (all_towns["lon"] <= east) &
                          (all_towns["lat"] >= south) & (all_towns["lat"] <= north)]
    if manual:
        major_rows = _pick_towns(all_towns, towns or [])
        minor_rows = _pick_towns(all_towns, minor_towns or [])
        minor_rows = minor_rows[~minor_rows.index.isin(major_rows.index)]
        candidates = pd.concat([major_rows.assign(tier="major"), minor_rows.assign(tier="minor")])
        max_towns = len(candidates)
    else:
        candidates = all_towns[all_towns["pop"] >= min_pop]
        if state_min_pop:
            candidates = candidates[candidates["pop"] >= candidates["admin1"].map(state_min_pop).fillna(min_pop)]
        candidates = candidates.assign(tier="major")
    if candidates.empty:
        return []

    # lat/lon -> map projection -> figure pixels
    xy = ax.projection.transform_points(DATA_CRS, candidates["lon"].to_numpy(), candidates["lat"].to_numpy())
    pixels = ax.transData.transform(xy[:, :2])

    renderer = fig.canvas.get_renderer()
    gap = label_gap * px_per_pt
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
    rect_boxes = []
    for rect in avoid_rects or []:
        if rect is not None:
            (rx0, ry0), (rx1, ry1) = ax.transAxes.transform([rect[:2], rect[2:]])
            rect_boxes.append((rx0, ry0, rx1, ry1))
    free = set(_pick_towns(all_towns, over_rects).index) if over_rects else set()
    custom = {}
    for key, over in (overrides or {}).items():
        rows = _pick_towns(all_towns, [key])
        if not rows.empty:
            custom[rows.index[0]] = over

    placed = []
    named_xy = []
    dots = {tier: ([], []) for tier in tiers}
    for idx, (name, lat, lon, tier), (x, y) in zip(candidates.index, candidates[["name", "lat", "lon", "tier"]].itertuples(index=False), pixels):
        if len(placed) >= max_towns:
            break
        if not (np.isfinite(x) and np.isfinite(y)):
            continue
        look = tiers[tier]
        blocked = taken if idx in free else taken + rect_boxes
        dot_r = look["dot_size"] / 2 * px_per_pt
        dot = (x - dot_r, y - dot_r, x + dot_r, y + dot_r)
        if not inside(dot) or (not manual and any(np.hypot(x - nx, y - ny) < spacing for nx, ny in named_xy)):
            continue
        # name the town beside its dot. a town under avoid boxes is named off
        # their edge instead, without a dot, and so is a town with no room
        # beside its dot but an avoid point (e.g. its airport) close by
        under = [box for box in avoid_boxes if overlaps(dot, box)]
        if under:
            x0s, y0s, x1s, y1s = zip(*under)
            anchors = [(min(x0s), min(y0s), max(x1s), max(y1s))]
        else:
            anchors = [] if any(overlaps(dot, box) for box in blocked) else [dot]
            if avoid_px:
                dist = [np.hypot(x - ax_x, y - ax_y) for ax_x, ax_y in avoid_px]
                if min(dist) < spacing:
                    anchors.append(avoid_boxes[int(np.argmin(dist))])

        over = custom.get(idx, {})
        position = over.get("position")
        if position and anchors:
            # the town's METAR box first, when it has one close by
            station = anchors[0] if under else (anchors[-1] if anchors[-1] is not dot else None)
            if station is not None:
                anchors = [station] + [a for a in anchors if a is not station]

        text = over.get("text", name)
        text = text.upper() if look["upper"] else text
        font = FontProperties(size=look["fontsize"], weight=look["weight"], style=look["style"])
        if "\n" in text:
            probe = Text(0, 0, text, fontproperties=font, linespacing=1.0)
            probe.set_figure(fig)
            extent = probe.get_window_extent(renderer)
            w, h = extent.width, extent.height
        else:
            w, h, _ = renderer.get_text_width_height_descent(text, font, ismath=False)
        spot = None
        got_position = False
        for anchor in anchors:
            left, bottom, right, top = anchor[0] - gap, anchor[1] - gap, anchor[2] + gap, anchor[3] + gap
            # right, left, above, or below the dot (or box), or a corner
            # when asked for
            spots = {"right": ((right, y - h / 2, right + w, y + h / 2), (right - x, 0), dict(ha="left", va="center")),
                     "left": ((left - w, y - h / 2, left, y + h / 2), (left - x, 0), dict(ha="right", va="center")),
                     "above": ((x - w / 2, top, x + w / 2, top + h), (0, top - y), dict(ha="center", va="bottom")),
                     "below": ((x - w / 2, bottom - h, x + w / 2, bottom), (0, bottom - y), dict(ha="center", va="top")),
                     "upper right": ((right, top, right + w, top + h), (right - x, top - y), dict(ha="left", va="bottom")),
                     "upper left": ((left - w, top, left, top + h), (left - x, top - y), dict(ha="right", va="bottom")),
                     "lower right": ((right, bottom - h, right + w, bottom), (right - x, bottom - y), dict(ha="left", va="top")),
                     "lower left": ((left - w, bottom - h, left, bottom), (left - x, bottom - y), dict(ha="right", va="top"))}
            order = ["right", "left", "above", "below"]
            if position:
                order = [position] + [o for o in order if o != position]
            options = [spots[o] for o in order]
            # the nudge moves the asked-for spot only, and that spot is
            # checked where the nudge puts it. a nudge toward the anchor
            # may go into the anchor's own (station) box, so that box,
            # and the ones it was merged from, don't count against it
            if position and "nudge" in over:
                dx, dy = (v * px_per_pt for v in over["nudge"])
                box, offset, align = options[0]
                options[0] = ((box[0] + dx, box[1] + dy, box[2] + dx, box[3] + dy), (offset[0] + dx, offset[1] + dy), align)
                own = [anchor] + (under if anchor is not dot else [])
                nudged = options[0][0]
                if inside(nudged) and not any(overlaps(nudged, other) for other in blocked if not any(other is o for o in own)):
                    spot, got_position = (anchor, *options[0]), True
                    break
                options = options[1:]
            spot = next(((anchor, *option) for option in options
                         if inside(option[0]) and not any(overlaps(option[0], other) for other in blocked)), None)
            if spot:
                got_position = position is not None and spot[1] is spots[position][0]
                break
        if spot is None:
            continue

        anchor, box, offset, align = spot
        if position and not got_position:
            print(f"    TOWN LABELS: NO ROOM FOR {name} AT {position.upper()}, PLACED IT WHERE IT FITS")
        ax.annotate(text, (lon, lat), xycoords=DATA_CRS._as_mpl_transform(ax), linespacing=1.0, multialignment="center",
                    xytext=(offset[0] / px_per_pt, offset[1] / px_per_pt), textcoords="offset points",
                    fontproperties=font, color=look["color"], alpha=look["alpha"], zorder=zorder, annotation_clip=False,
                    path_effects=[withStroke(linewidth=look["outline_width"], foreground=look["outline_color"], alpha=look["outline_alpha"])], **align)
        named_xy.append((x, y))
        placed.append(name)
        if anchor is dot:
            taken += [dot, box]
            dots[tier][0].append(lon)
            dots[tier][1].append(lat)
        else:
            taken.append(box)

    if manual and len(placed) < len(candidates):
        skipped = [name for name in candidates["name"] if name not in placed]
        print(f"    TOWN LABELS: NO ROOM FOR: {', '.join(skipped)}")

    # each tier's dots in one call
    for tier, (dot_lons, dot_lats) in dots.items():
        if dot_lons:
            look = tiers[tier]
            ax.scatter(dot_lons, dot_lats, s=look["dot_size"] ** 2, color=look["color"], alpha=look["alpha"],
                       edgecolors=look["outline_color"], linewidths=0.8, transform=DATA_CRS, zorder=zorder)

    return placed
