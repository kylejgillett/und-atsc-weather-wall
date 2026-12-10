##########################################################
#        DAILY CLIMATE STATS FROM ACIS (RCC-ACIS)
#  (c) KYLE J GILLETT, UNIVERSITY OF NORTH DAKOTA, 2026
##########################################################

# imports
import pandas as pd
import numpy as np
import requests


# send a request to ACIS and return the json
def acis_request(params):
    response = requests.post("https://data.rcc-acis.org/StnData", json=params, timeout=30)
    response.raise_for_status()
    data = response.json()
    if "error" in data:
        raise ValueError(data["error"])
    return data


# ACIS values are strings: "M" is missing and "T" is a trace
def to_number(value):
    if value == "T":
        return 0.0
    try:
        return float(value)
    except ValueError:
        return np.nan


# fetch data
# climate_id is any station id ACIS knows (KGFK, USC00321435...), date is the local day to get stats for
def get_climate_stats(climate_id, date):

    names = ["maxt", "mint", "avgt", "pcpn", "snow"]

    try:
        # every day of the month so far: observed values, their normals and the snow depth
        daily = acis_request({
            "sid": climate_id, "sdate": date.strftime("%Y-%m-01"), "edate": date.strftime("%Y-%m-%d"), "meta": "name",
            "elems": [{"name": n} for n in names] + [{"name": n, "normal": "1"} for n in names] + [{"name": "snwd"}],
        })

        # record high and low for this calendar day, with the year each was set
        # (one value per year back to 1872, a leap year so Feb 29 is a valid start)
        records = acis_request({
            "sid": climate_id, "sdate": date.strftime("1872-%m-%d"), "edate": date.strftime("%Y-%m-%d"),
            "elems": [{"name": "maxt", "interval": [1, 0, 0], "duration": "dly", "smry": {"reduce": "max", "add": "date"}, "smry_only": 1},
                      {"name": "mint", "interval": [1, 0, 0], "duration": "dly", "smry": {"reduce": "min", "add": "date"}, "smry_only": 1}],
        })
        (record_high, high_date), (record_low, low_date) = records["smry"]

    except (requests.exceptions.RequestException, ValueError, KeyError) as e:
        raise RuntimeError(f"{climate_id} ACIS CLIMATE DATA UNAVAILABLE") from e


    # read the daily rows into pandas: the last row is today, the rows before it are the month to date
    df = pd.DataFrame([[to_number(value) for value in row[1:]] for row in daily["data"]],
                      columns=names + [f"{n}_normal" for n in names] + ["snwd"])
    today = df.iloc[-1]
    month = df.iloc[:-1]

    # month to date value and its departure from normal, over the days that reported
    def month_to_date(name, total=False):
        rows = month.dropna(subset=[name])
        scale = len(rows) if total else 1
        return rows[name].mean() * scale, (rows[name] - rows[f"{name}_normal"]).mean() * scale

    month_temp, month_temp_dep = month_to_date("avgt")
    month_pcpn, month_pcpn_dep = month_to_date("pcpn", total=True)
    month_snow, month_snow_dep = month_to_date("snow", total=True)
    snow_depth = df["snwd"].dropna()

    # return dict of stats (np.nan where the station does not report a value)
    return {
        "name": daily["meta"]["name"],
        "normal_high": today["maxt_normal"], "normal_low": today["mint_normal"],
        "record_high": to_number(record_high), "record_high_year": high_date[:4],
        "record_low": to_number(record_low), "record_low_year": low_date[:4],
        "month_temp": month_temp, "month_temp_dep": month_temp_dep,
        "month_pcpn": month_pcpn, "month_pcpn_dep": month_pcpn_dep,
        "month_snow": month_snow, "month_snow_dep": month_snow_dep,
        "snow_depth": snow_depth.iloc[-1] if len(snow_depth) else np.nan,
    }