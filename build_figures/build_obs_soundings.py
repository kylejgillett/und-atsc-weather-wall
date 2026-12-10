##########################################################
#           REGIONAL OBS SOUNDING PLOTS SCRIPT
#  (c) KYLE J GILLETT, UNIVERSITY OF NORTH DAKOTA, 2025
##########################################################

# runs every hour (upload/upload_soundings.sh). each site's sounding is
# fetched from UWyo (slow) once per launch cycle and kept in a local
# cache, then replotted from the cache every run (fresh radar inset)
# until the next cycle replaces it.
#
# the wall can only delete soundings by time, so every sounding graphic
# (these + BUFKIT) shares one timestamp: the cycle on display. the set
# moves to a new cycle all at once, when every site has it (or after
# POST_DEADLINE), so the wall never shows two cycles of a site and never
# goes blank between cycles. the cycle on display is written to
# CYCLE_FILE for build_bufkit_soundings.py.

print("############\nSCRIPT RUNNING\n############")
import time as comp_time
st = comp_time.time()

import warnings
warnings.filterwarnings("ignore")


import sounderpy as spy
from datetime import datetime, timedelta, timezone
import glob
import os
import pickle
import sys

# get script dir
script_dir = os.path.dirname(os.path.abspath(__file__))

# get the parent dir 
project_root = os.path.abspath(os.path.join(script_dir, ".."))
if project_root not in sys.path:
    sys.path.append(project_root)
from utils.utils import *
from utils.style import *
import matplotlib.pyplot as plt

# Weather Wall watermark and UND logo on every sounding figure
spy.set_watermark(**SOUNDING_WATERMARK, logo=os.path.join(project_root, "utils", "images", "und-logo.png"))


SITES = ["kbis", "kabr", "kggw", "kunr", "kinl", "kmpx"]

# routine launches are 00z and 12z; UWyo usually has them ~75 min later
POST_DELAY = timedelta(minutes=75)

# after this, move to the new cycle even if a site still hasn't reported
POST_DEADLINE = timedelta(hours=3)

CACHE_DIR = os.path.join(project_root, "staged_figures", "soundings", "cache")
CYCLE_FILE = os.path.join(CACHE_DIR, "cycle.txt")
os.makedirs(CACHE_DIR, exist_ok=True)



def cache_path(site, cycle, ext="pkl"):
    return os.path.join(CACHE_DIR, f"{site}_{cycle:%Y%m%d%H}.{ext}")



# (site, cycle) fetches tried this run, so a missing site is asked for once
tried = set()


def get_data(site, cycle, retry=True):
    # a site's data for one cycle: from the cache, or fetched and cached.
    # a failed fetch leaves a .miss marker, so with retry=False (an older
    # cycle) a site that didn't launch isn't asked for again every hour
    path = cache_path(site, cycle)
    if os.path.exists(path):
        with open(path, "rb") as f:
            return pickle.load(f)

    miss_path = cache_path(site, cycle, "miss")
    if (site, cycle) in tried or (not retry and os.path.exists(miss_path)):
        return None
    tried.add((site, cycle))

    try:
        data = spy.get_obs_data(site, f"{cycle:%Y}", f"{cycle:%m}", f"{cycle:%d}", f"{cycle:%H}", hush=True)
    except Exception as e:
        print(f"    NO {cycle:%HZ} DATA YET FOR {site.upper()} -- {e}")
        open(miss_path, "w").close()
        return None

    # write beside, then swap in, so a killed run can't leave half a file
    with open(path + ".part", "wb") as f:
        pickle.dump(data, f)
    os.replace(path + ".part", path)
    return data



#################################
# PICK THE CYCLE TO SHOW
#################################
utc_now = datetime.now(timezone.utc)

# newest 00z/12z cycle that should be posted by now, and the one before it
posted = utc_now - POST_DELAY
latest = posted.replace(hour=0 if posted.hour < 12 else 12, minute=0, second=0, microsecond=0)
previous = latest - timedelta(hours=12)

# fetch whatever's missing for the newest cycle (cached sites are instant)
have_latest = [site for site in SITES if get_data(site, latest) is not None]

if len(have_latest) == len(SITES) or (have_latest and utc_now >= latest + POST_DEADLINE):
    cycle = latest
else:
    cycle = previous

print(f"    SHOWING {cycle:%Y-%m-%d %HZ} ({len(have_latest)}/{len(SITES)} SITES IN FOR {latest:%HZ})")

with open(CYCLE_FILE, "w") as f:
    f.write(f"{cycle:%Y%m%d%H}")

# drop cache files older than the previous cycle
for path in glob.glob(os.path.join(CACHE_DIR, "*_??????????.*")):
    stamp = os.path.basename(path).rsplit("_", 1)[1].split(".")[0]
    if stamp < f"{previous:%Y%m%d%H}":
        os.remove(path)



#################################
# OBS SOUNDINGS
#################################
for i, site in enumerate(SITES, start=3):
    try:
        data = get_data(site, cycle, retry=(cycle == latest))
        if data is None:
            print(f"    !!! NO {cycle:%HZ} DATA FOR {site.upper()}")
            continue

        obs_filename = build_filename("staged_figures/soundings/", "sounding", cycle, variant=f"{i:02d}-obs-{site}")

        # grid.color mutes the skew-t grid lines (the theme doesn't cover them)
        with plt.rc_context({"grid.color": GRID_COLOR}):
            spy.build_sounding(data, special_parcels='simple', dark_mode=True, map_zoom=1, color_blind=True, radar='mosaic', mode='auto',
                               theme=SOUNDING_THEME, save=True, filename=obs_filename)
        plt.close('all')
        print(f"    FINISHED {site.upper()} OBS SOUNDING")

    except Exception as e:
        print(f"    !!! {site.upper()} OBS SOUNDING FAILED -- {e}")
#############################################################################################################################################################################
#############################################################################################################################################################################
#############################################################################################################################################################################


elapsed_time = comp_time.time() - st
print(f"############\nSCRIPT FINISHED: time: {comp_time.strftime('%H:%M:%S', comp_time.gmtime(elapsed_time))}\n############")
