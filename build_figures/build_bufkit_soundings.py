##########################################################
#           BUFKIT F00 SOUNDING PLOTS SCRIPT
#  (c) KYLE J GILLETT, UNIVERSITY OF NORTH DAKOTA, 2025
##########################################################


print("############\nSCRIPT RUNNING\n############")
import time as comp_time
st = comp_time.time()

import warnings
warnings.filterwarnings("ignore")

import sounderpy as spy
from datetime import datetime, timedelta, timezone
import os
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


utc_now = datetime.now(timezone.utc)

# every sounding graphic shares the timestamp of the observed cycle on
# display, picked by build_obs_soundings.py (which runs first)
CYCLE_FILE = os.path.join(project_root, "staged_figures", "soundings", "cache", "cycle.txt")
try:
    with open(CYCLE_FILE) as f:
        set_date = datetime.strptime(f.read().strip(), "%Y%m%d%H").replace(tzinfo=timezone.utc)
except (OSError, ValueError):
    # no cycle picked yet (e.g. run by hand): the latest 00z/12z
    set_date = utc_now.replace(hour=0 if utc_now.hour < 12 else 12, minute=0, second=0, microsecond=0)



#################################
# KGFK BUFKIT SOUNDING
#################################
gfk_data = spy.get_bufkit_data('hrrr', "kgfk", 1)

snd_date = gfk_data['site_info']['valid-time']
snd_dt = datetime(int(snd_date[0]), int(snd_date[1]), int(snd_date[2]), int(snd_date[3]), tzinfo=timezone.utc)

analysis_filename = build_filename("staged_figures/soundings/", "sounding", set_date, variant="01-anl-kgfk")

# grid.color mutes the skew-t grid lines (the theme doesn't cover them)
with plt.rc_context({"grid.color": GRID_COLOR}):
    spy.build_sounding(gfk_data, special_parcels='simple', dark_mode=True, map_zoom=1, color_blind=True, radar='mosaic', mode='auto',
                       theme=SOUNDING_THEME, save=True, filename=analysis_filename)
print("    FINISHED GFK BUFKIT SOUNDING")
#############################################################################################################################################################################
#############################################################################################################################################################################
#############################################################################################################################################################################



#################################
# KGFK BUFKIT SOUNDING COMPOSITE
#################################

offsets = [24, 18, 12, 6]

datas = []
for hrs in offsets:

    # format date/time
    t = utc_now - timedelta(hours=hrs)
    yy = t.strftime("%Y")
    mm = t.strftime("%m")
    dd = t.strftime("%d")
    hh = t.strftime("%H")

    # get data 
    datas.append(spy.get_bufkit_data('hrrr', "kgfk", 0, yy, mm, dd, hh))

datas.append(gfk_data)

snd_date = datas[-1]['site_info']['valid-time']
snd_dt = datetime(int(snd_date[0]), int(snd_date[1]), int(snd_date[2]), int(snd_date[3]), tzinfo=timezone.utc)

composite_filename = build_filename("staged_figures/soundings/", f"sounding", set_date, variant='02-cmp-kgfk')

with plt.rc_context({"grid.color": GRID_COLOR}):
    spy.build_composite(datas, cmap='viridis', dark_mode=True, lw_to_use=[4 for data in datas], alphas_to_use=[1, 0.9, 0.8, 0.7, 0.6][::-1],
                        theme=SOUNDING_THEME, save=True, filename=composite_filename)


print("    FINISHED GFK EVOLUTION COMPOSITE SOUNDING")
#############################################################################################################################################################################
#############################################################################################################################################################################
#############################################################################################################################################################################


elapsed_time = comp_time.time() - st
print(f"############\nSCRIPT FINISHED: time: {comp_time.strftime('%H:%M:%S', comp_time.gmtime(elapsed_time))}\n############")
