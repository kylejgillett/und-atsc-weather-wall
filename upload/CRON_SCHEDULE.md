# Weather Wall Cron Job Scheduling

All Weather Wall uploader jobs are executed with:

    upload/run_job.sh

Logs are found at:

    /home/kjgill/weather_wall/logs

<br>

<br>

<br>



## Schedule


| Time | Schedule | Scripts |
|---|---|---|
| `:00` | Every 15 minutes | `upload_local_nexrad_analysis.sh` + `upload_regional_rap_analysis.sh` + `upload_ceilometer.sh` |
| `:04` | 03, 09, 15, 21 UTC | `upload_gfs_forecasts.sh` + `upload_gfk_forecast_meteogram.sh` |
| `:15` | Every 15 minutes | `upload_local_nexrad_analysis.sh` + `upload_regional_rap_analysis.sh` + `upload_ceilometer.sh` |
| `:30` | Every 15 minutes | `upload_local_nexrad_analysis.sh` + `upload_regional_rap_analysis.sh` + `upload_ceilometer.sh` |
| `:34` | Every hour | `upload_hrrr_forecasts.sh` + `upload_outlooks.sh` |
| `:45` | Every 15 minutes | `upload_local_nexrad_analysis.sh` + `upload_regional_rap_analysis.sh` + `upload_ceilometer.sh` |
| `:50` | Every hour | `upload_asos.sh` + `upload_soundings.sh` + `upload_conus_rap_analysis.sh` |

<br>

<br>

<br>

## Crontab

    # ============================================================
    # UND ATMOSPHERIC SCIENCES WEATHER WALL
    # OPERATIONAL SCHEDULE
    # ============================================================

    SHELL=/bin/bash
    CRON_TZ=UTC

    REPO=/home/kyle.gillett/und-atsc-weather-wall
    LOGDIR=/home/kyle.gillett/weather_wall_logs


    # Quarter-hourly analysis: Local NEXRAD -> Regional RAP -> Ceilometer
    */15 * * * * $REPO/upload/run_job.sh upload_local_nexrad_analysis.sh upload_regional_rap_analysis.sh upload_ceilometer.sh >> $LOGDIR/quarter_hourly_analysis.log 2>&1


    # 6-hourly forecast: GFS -> NWS FGF/GEFS Forecast Meteogram: 03:04, 09:04, 15:04, 21:04 UTC
    4 3,9,15,21 * * * $REPO/upload/run_job.sh upload_gfs_forecasts.sh upload_gfk_forecast_meteogram.sh >> $LOGDIR/6_hourly_forecast.log 2>&1


    # Hourly forecast: HRRR -> Outlooks
    34 * * * * $REPO/upload/run_job.sh upload_hrrr_forecasts.sh upload_outlooks.sh >> $LOGDIR/hourly_forecast.log 2>&1


    # Hourly analysis: ASOS -> Soundings (BUFKIT + observed) -> CONUS RAP
    50 * * * * $REPO/upload/run_job.sh upload_asos.sh upload_soundings.sh upload_conus_rap_analysis.sh >> $LOGDIR/hourly_analysis.log 2>&1