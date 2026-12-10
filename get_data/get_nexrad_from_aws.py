import warnings
warnings.filterwarnings("ignore")

import os
from contextlib import contextmanager, redirect_stderr, redirect_stdout
@contextmanager
def suppress_stdout_stderr():
    """A context manager that redirects stdout and stderr to devnull"""
    with open(os.devnull, 'w') as fnull:
        with redirect_stderr(fnull) as err, redirect_stdout(fnull) as out:
            yield (err, out)

with suppress_stdout_stderr():
    import pyart

import sys
import os
import fsspec
from datetime import datetime, timedelta, timezone


def get_radar(date=None, nexrad_site="KMVX", max_age=timedelta(hours=2)):

    # now, unless a time is given (a default of datetime.now() would be
    # set once, when this module is imported)
    curr_dt = date if date is not None else datetime.now(timezone.utc)
    oldest_dt = curr_dt - max_age

    fs = fsspec.filesystem('s3', anon=True)

    # list the site's folder for each UTC day in the window (one request
    # each, ~100-300 files a day) instead of searching minute by minute
    days = sorted({oldest_dt.date(), curr_dt.date()})
    files = []
    for day in days:
        try:
            listing = fs.ls(f"unidata-nexrad-level2/{day:%Y/%m/%d}/{nexrad_site}/", detail=False)
        except FileNotFoundError:
            continue
        files.extend(f for f in listing if not f.endswith('_MDM'))

    # keep scans from the last max_age (scan time is in the file name,
    # e.g. KMVX20261209_114330_V06)
    oldest_name = f"{nexrad_site}{oldest_dt:%Y%m%d_%H%M%S}"
    newest_name = f"{nexrad_site}{curr_dt:%Y%m%d_%H%M%S}"
    files = [f for f in files if oldest_name <= f.split('/')[-1][:len(oldest_name)] <= newest_name]

    if files:
        files = sorted(files)
        file = files[-1]
    else:
        raise FileNotFoundError("    > RADAR ERROR: No single-site radar scan found")

    # only the lowest sweep is plotted, so only read that one
    radar = pyart.io.read_nexrad_archive("s3://" + file, scans=[0])

    # extract timestamp from filename
    scan_time = str(file[51:53] + ':' + file[53:55])
    scan_date = str(file[42:46] + '-' + file[46:48] + '-' + file[48:50])
    scan_timestamp = str(scan_date + ' | ' + scan_time)
    print(f"    RADAR SCAN LOADED.....Site: {nexrad_site} Scan: {scan_timestamp}z")

    return radar, scan_timestamp