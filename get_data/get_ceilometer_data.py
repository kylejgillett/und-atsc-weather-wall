##########################################################
#     VAISALA CL61 CEILOMETER DATA FROM FTPS SERVER
#  (c) KYLE J GILLETT, UNIVERSITY OF NORTH DAKOTA, 2026
##########################################################

# imports
import os
import re
import ssl
import sys
import time
import ftplib
from datetime import datetime, timedelta, timezone
import numpy as np
import xarray as xr


# get script dir & project root
script_dir = os.path.dirname(os.path.abspath(__file__))
project_root = os.path.abspath(os.path.join(script_dir, ".."))

# where each file sits while it's being read, files are deleted straight after (temp_files is git-ignored)
LOCAL_DIR = os.path.join(project_root, "temp_files", "ceilometer")

# the averaged profiles from each file are kept here (one small file per raw file, about
# 10 MB for 24 hours), so a run only downloads the files that are new since the last one
CACHE_DIR = os.path.join(LOCAL_DIR, "cache")

# server settings come from the environment (~/.config/weather-wall/env on the VM)
# so the read-only login never lands in the repo:
#   CEILOMETER_FTP_HOST   server hostname (stormlight.atmos.und.edu)
#   CEILOMETER_FTP_USER   username
#   CEILOMETER_FTP_PASS   password
#   CEILOMETER_FTP_DIR    remote directory holding the data files. The login is locked to
#                         /home/atscsensors/ftp, so this is /Surface/CliffordHallRoof/Ceilometer
#   CEILOMETER_FTP_VERIFY set to 0 only if the server uses a self-signed certificate (optional)
FTP_PORT = 21

# the CL61 names its files <prefix>_YYYYMMDD_HHmmss.nc (UTC), one file every 10 minutes
FILE_PATTERN = re.compile(r"_(\d{8}_\d{6})\.nc$")
FILE_MINUTES = 10



# the server needs explicit FTPS ("FTP over TLS" on port 21), not SFTP and not plain FTP.
# ftplib.FTP_TLS does that, this subclass also reuses the control channel's TLS session
# for each data connection, which many FTPS servers require (otherwise LIST/RETR fail
# with "522 SSL connection failed; session reuse required" or just hang)
class ReusedSessionFTP_TLS(ftplib.FTP_TLS):

    def ntransfercmd(self, cmd, rest=None):
        conn, size = ftplib.FTP.ntransfercmd(self, cmd, rest)
        if self._prot_p:
            conn = self.context.wrap_socket(conn, server_hostname=self.host, session=self.sock.session)
        return conn, size



# open an encrypted connection, log in and move to the data directory
def connect_ceilometer_ftps(timeout=60):

    try:
        host = os.environ["CEILOMETER_FTP_HOST"]
        user = os.environ["CEILOMETER_FTP_USER"]
        password = os.environ["CEILOMETER_FTP_PASS"]
    except KeyError as e:
        raise RuntimeError(f"CEILOMETER FTPS SETTING {e} IS NOT SET IN THE ENVIRONMENT") from e

    # verify the server certificate unless told not to
    context = ssl.create_default_context()
    if os.environ.get("CEILOMETER_FTP_VERIFY", "1") == "0":
        context.check_hostname = False
        context.verify_mode = ssl.CERT_NONE

    ftps = ReusedSessionFTP_TLS(context=context, timeout=timeout)
    ftps.connect(host, FTP_PORT)
    # login() sends AUTH TLS first, so the username & password are encrypted
    ftps.login(user, password)
    # encrypt the data channel too (listings and file transfers)
    ftps.prot_p()
    ftps.set_pasv(True)

    remote_dir = os.environ.get("CEILOMETER_FTP_DIR", "")
    if remote_dir:
        ftps.cwd(remote_dir)

    return ftps



# pull the UTC timestamp out of a CL61 filename, None if it isn't a CL61 data file
def file_time(name):

    match = FILE_PATTERN.search(name)
    if match is None:
        return None
    return datetime.strptime(match.group(1), "%Y%m%d_%H%M%S").replace(tzinfo=timezone.utc)



# list the CL61 files in the data directory, returns [(file time, name), ...] oldest first.
# the directory holds every file the instrument has ever sent, so files are picked by the
# time in their name (one NLST call) rather than asking the server for each file's date
def list_ceilometer_files(ftps):

    files = []
    for name in ftps.nlst():
        name = os.path.basename(name)
        valid = file_time(name)
        if valid is not None:
            files.append((valid, name))

    return sorted(files)



# read one downloaded CL61 file into a dataset (variable names from the CL61 User Guide, table 19):
#   beta_att            (time, range)   attenuated volume backscatter coefficient, 1/(m*sr)
#   linear_depol_ratio  (time, range)   linear depolarization ratio
#   cloud_base_heights  (time, layer)   detected cloud base heights, up to 5 layers
#   beta_noise          (time)          backscatter noise level, noise at a given range = beta_noise * range**2
#   time is UTC (end of each averaging period), range and cloud bases are returned in meters
#
# the instrument writes a profile every 5 seconds at 4.8 m spacing, which is far finer than the
# figure can show and very noisy, so the profiles are averaged into time_bin x range_bin blocks
# (12 x 5 = 1 minute x 24 m). That cuts the noise by about 8x and the memory used by 60x
CL61_VARS = ["beta_att", "p_pol", "x_pol", "cloud_base_heights"]
FT_TO_M = 0.3048
# the top of the profile (well above any cloud here) is used to measure the noise
NOISE_RANGE_M = 13500

def read_ceilometer_file(path, max_range_m=None, time_bin=12, range_bin=5):

    try:
        # the engine is named so xarray doesn't load every file-format plugin it has to guess the type
        with xr.open_dataset(path, engine="netcdf4") as raw:
            ds = raw[CL61_VARS]

            # the instrument can be set to report heights in feet, the plots expect meters
            if str(raw["range"].attrs.get("units", "m")).lower().startswith("f"):
                ds = ds.assign_coords(range=ds["range"] * FT_TO_M)
                ds["cloud_base_heights"] = ds["cloud_base_heights"] * FT_TO_M

            # block average, each block is stamped with the time of its last profile
            cloud_base = ds["cloud_base_heights"].coarsen(time=time_bin, boundary="trim", coord_func="max").median()
            ds = ds[["beta_att", "p_pol", "x_pol"]].coarsen(
                time=time_bin, range=range_bin, boundary="trim", coord_func={"time": "max", "range": "mean"}).mean()
            ds["cloud_base_heights"] = cloud_base

            # depolarization ratio from the averaged cross & parallel signals, averaging
            # the instrument's own per-profile ratios would mostly be averaging noise
            ds["linear_depol_ratio"] = (ds["x_pol"] / ds["p_pol"]).where(ds["p_pol"] > 0)
            ds = ds.drop_vars(["p_pol", "x_pol"])

            # the backscatter is range corrected, so its noise grows with range squared.
            # measure the scatter at the top of each profile and scale it by range**2
            top = ds["beta_att"].sel(range=slice(NOISE_RANGE_M, None))
            top_noise = 1.4826 * abs(top - top.median("range")).median("range")
            ds["beta_noise"] = top_noise / (top["range"] ** 2).mean()

            # only keep the levels that will be plotted
            if max_range_m is not None:
                ds = ds.sel(range=slice(0, max_range_m))

            return ds.load()

    except (OSError, KeyError, ValueError) as e:
        # one bad file shouldn't stop the figure
        print(f"    WARNING: SKIPPING UNREADABLE CEILOMETER FILE {os.path.basename(path)}.....{str(e).splitlines()[0][:80]}")
        return None



# the averaged profiles of one raw file, from the cache. None if they aren't cached
def read_cached_profiles(name):

    path = os.path.join(CACHE_DIR, name)
    if not os.path.exists(path):
        return None

    try:
        with xr.open_dataset(path, engine="netcdf4") as ds:
            return ds.load()
    except Exception as e:
        # a cache file that can't be read is thrown out, the raw file is downloaded again
        print(f"    WARNING: REMOVING UNREADABLE CEILOMETER CACHE FILE {name}.....{str(e).splitlines()[0][:80]}")
        try:
            os.remove(path)
        except OSError:
            pass
        return None



# save the averaged profiles of one raw file to the cache. written to a .part file and
# renamed when complete, so a run that is killed never leaves half a cache file behind.
# the cache only saves time, so a failed save never stops the figure
def save_cached_profiles(name, ds):

    path = os.path.join(CACHE_DIR, name)
    part_path = path + ".part"
    try:
        os.makedirs(CACHE_DIR, exist_ok=True)
        ds.to_netcdf(part_path, engine="netcdf4")
        os.replace(part_path, path)
    except Exception as e:
        print(f"    WARNING: COULD NOT CACHE CEILOMETER PROFILES {name}.....{str(e).splitlines()[0][:80]}")
        if os.path.exists(part_path):
            os.remove(part_path)



# remove cached profiles that are older than the plot window (and any leftover .part files)
def clear_old_cached_profiles(cutoff):

    if not os.path.isdir(CACHE_DIR):
        return

    for name in os.listdir(CACHE_DIR):
        valid = file_time(name)
        if name.endswith(".part") or (valid is not None and valid < cutoff):
            try:
                os.remove(os.path.join(CACHE_DIR, name))
            except OSError:
                pass



# remove any ceilometer files left in the download folder (e.g. from a run that was killed)
def clear_ceilometer_files():

    if os.path.isdir(LOCAL_DIR):
        for name in os.listdir(LOCAL_DIR):
            if name.endswith((".nc", ".part")):
                os.remove(os.path.join(LOCAL_DIR, name))



# fetch + read the last `hours` hours of data.
# the raw files are big (about 6 MB each, 800 MB for 24 hours) so none of them are kept on disk:
# each file is downloaded, averaged down into memory and deleted before the next one is fetched.
# only the averaged profiles are kept (CACHE_DIR), so the next run downloads just the new files
def get_ceilometer_data(hours=24, max_range_m=None, max_retries=4):

    os.makedirs(LOCAL_DIR, exist_ok=True)
    clear_ceilometer_files()

    # one extra file back, a file can hold data from either side of the time in its name
    cutoff = datetime.now(timezone.utc) - timedelta(hours=hours, minutes=2 * FILE_MINUTES)

    clear_old_cached_profiles(cutoff)

    # files already read, kept across retries so a dropped connection picks up where it left off
    finished = {}
    downloaded = 0

    for attempt in range(1, max_retries + 1):

        ftps = None

        try:
            ftps = connect_ceilometer_ftps()

            files = [(valid, name) for valid, name in list_ceilometer_files(ftps) if valid >= cutoff]

            # the newest file may still be arriving on the server, so it is
            # downloaded again every run and never cached
            newest = files[-1][1] if files else None

            for valid, name in files:
                if name in finished:
                    continue

                if name != newest:
                    cached = read_cached_profiles(name)
                    if cached is not None:
                        finished[name] = cached
                        continue

                local_path = os.path.join(LOCAL_DIR, name)
                try:
                    with open(local_path, "wb") as f:
                        ftps.retrbinary(f"RETR {name}", f.write)
                    # every level is kept here, so the cache works for any max_range_m
                    finished[name] = read_ceilometer_file(local_path)
                    downloaded += 1
                finally:
                    # pitch the raw file whether or not the download & read worked
                    if os.path.exists(local_path):
                        os.remove(local_path)

                if finished[name] is not None and name != newest:
                    save_cached_profiles(name, finished[name])

            break

        except ftplib.all_errors as e:
            print(f"    CEILOMETER FTPS REQUEST FAILED (attempt {attempt}/{max_retries}).....{e}")

            # a bad login or missing directory won't fix itself, and repeated
            # bad logins can get the account locked out, so don't retry those
            if isinstance(e, ftplib.error_perm) or attempt == max_retries:
                raise RuntimeError("CEILOMETER DATA UNAVAILABLE FROM FTPS SERVER") from e

            # progressive retry delay:
            # 5 sec, 10 sec, 15 sec...
            wait_time = 5 * attempt
            print(f"    RETRYING CEILOMETER FTPS IN {wait_time} SECONDS...")
            time.sleep(wait_time)

        finally:
            if ftps is not None:
                try:
                    ftps.quit()
                except ftplib.all_errors:
                    ftps.close()

    if not finished:
        raise RuntimeError(f"NO CEILOMETER FILES ON THE SERVER FROM THE LAST {hours} HOURS")

    datasets = [ds for ds in finished.values() if ds is not None]
    if not datasets:
        raise RuntimeError("NO READABLE CEILOMETER FILES")

    print(f"    CEILOMETER FILES.....{downloaded} DOWNLOADED, {len(finished) - downloaded} FROM CACHE")

    ds = xr.concat(datasets, dim="time", join="override").sortby("time")
    ds = ds.drop_duplicates("time")

    # only keep the levels that will be plotted
    if max_range_m is not None:
        ds = ds.sel(range=slice(0, max_range_m))

    # trim to the requested window
    start = np.datetime64(datetime.now(timezone.utc).replace(tzinfo=None) - timedelta(hours=hours))
    ds = ds.sel(time=slice(start, None))

    return ds



# run directly to check the connection and see what's on the server:
#   python get_data/get_ceilometer_data.py
if __name__ == "__main__":

    ftps = connect_ceilometer_ftps()
    print(f"CONNECTED: {ftps.getwelcome()}")
    print(f"TLS: {ftps.sock.version()}")
    print(f"REMOTE DIR: {ftps.pwd()}")

    files = list_ceilometer_files(ftps)
    ftps.quit()

    print(f"{len(files)} CL61 FILES" + (", SHOWING THE LAST 12" if len(files) > 12 else ""))
    for valid, name in files[-12:]:
        print(f"    {valid.strftime('%Y-%m-%d %H:%M:%SZ')}  {name}")
