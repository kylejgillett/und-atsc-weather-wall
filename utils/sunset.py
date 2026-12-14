##########################################################
#        SUNRISE AND SUNSET TIMES FOR A LOCATION
#  (c) KYLE J GILLETT, UNIVERSITY OF NORTH DAKOTA, 2026
##########################################################

# imports
import numpy as np
import pandas as pd


# sunrise and sunset (UTC) for a location on a local day, from the NOAA solar equations (good to about a minute)
# date is the local day as a UTC midnight timestamp, lon is negative west
def sun_times(lat, lon, date):

    gamma = 2 * np.pi / 365 * (date.dayofyear - 0.5)
    eq_time = 229.18 * (0.000075 + 0.001868 * np.cos(gamma) - 0.032077 * np.sin(gamma)
                        - 0.014615 * np.cos(2 * gamma) - 0.040849 * np.sin(2 * gamma))
    decl = (0.006918 - 0.399912 * np.cos(gamma) + 0.070257 * np.sin(gamma) - 0.006758 * np.cos(2 * gamma)
            + 0.000907 * np.sin(2 * gamma) - 0.002697 * np.cos(3 * gamma) + 0.00148 * np.sin(3 * gamma))

    # hour angle of the sun when its top edge is on the horizon (90.833 deg from the zenith, allowing for refraction)
    lat_rad = np.radians(lat)
    hour_angle = np.degrees(np.arccos(np.cos(np.radians(90.833)) / (np.cos(lat_rad) * np.cos(decl)) - np.tan(lat_rad) * np.tan(decl)))

    # minutes after 00Z of solar noon, then sunrise and sunset either side of it
    noon = 720 - 4 * lon - eq_time
    return date + pd.Timedelta(minutes=noon - 4 * hour_angle), date + pd.Timedelta(minutes=noon + 4 * hour_angle)
