##########################################################
#        NWS CONDITIONS ICONS FROM API.WEATHER.GOV
#  (c) KYLE J GILLETT, UNIVERSITY OF NORTH DAKOTA, 2026
##########################################################

# imports
import os
import requests
import matplotlib.pyplot as plt


# the NWS icon image for a code, downloaded once and then read from disk (None when it can't be had)
def get_nws_icon(code, day=True, cache_dir="utils/images/nws_icons"):

    if code is None:
        return None

    period = "day" if day else "night"
    path = os.path.join(cache_dir, f"{period}_{code}.png")
    try:
        if not os.path.exists(path):
            response = requests.get(f"https://api.weather.gov/icons/land/{period}/{code}?size=large",
                                    headers={"User-Agent": "weather-wall-figure-builder"}, timeout=15)
            response.raise_for_status()
            os.makedirs(cache_dir, exist_ok=True)
            with open(path, "wb") as f:
                f.write(response.content)
        return plt.imread(path)

    except Exception as e:
        print(f"    WARNING: NO NWS ICON FOR {period}/{code}.....{e}")
        return None
