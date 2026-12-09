#!/usr/bin/env bash

set -e
shopt -s nullglob

STAGE_DIR="staged_figures/soundings"

TYPE="sounding"
BASE_URL="https://weather.atmos.und.edu"

# Every sounding graphic (BUFKIT + observed) shares one timestamp: the
# observed cycle on display (see build_obs_soundings.py). Upload the whole
# set first, and only once every upload worked, delete what's older than
# it, so the wall never goes blank or shows two cycles at once.

# Clear old sounding graphics (the obs data cache in $STAGE_DIR/cache stays)
rm -f "$STAGE_DIR"/sounding_*.png

# Build new sounding graphics. Observed first: it picks the cycle the
# BUFKIT soundings are stamped with. A failed builder still lets the
# other's graphics upload, but the job is marked failed.
STATUS=0
python build_figures/build_obs_soundings.py || STATUS=1
python build_figures/build_bufkit_soundings.py || STATUS=1

FILES=("$STAGE_DIR"/sounding_*.png)
OBS_FILES=("$STAGE_DIR"/sounding_*_[0-9][0-9]-obs-*.png)

# No observed soundings means something's wrong (e.g. no cached data at
# all): leave the wall as it is rather than delete the soundings up there
if [ ${#OBS_FILES[@]} -eq 0 ]; then
    echo
    echo "  ! No observed soundings built. Nothing uploaded."
    exit 1
fi

# Shrink the PNGs before upload (256-color palette, no visible change)
python utils/compress_figures.py "${FILES[@]}"

# The shared timestamp
RAW_DATETIME=$(basename "${OBS_FILES[0]}" | grep -oE '[0-9]{8}_[0-9]{6}' | head -1)

DATE="${RAW_DATETIME%_*}"
TIME="${RAW_DATETIME#*_}"

DATETIME="${DATE:0:4}-${DATE:4:2}-${DATE:6:2}T${TIME:0:2}:${TIME:2:2}:${TIME:4:2}Z"

# Upload all sounding graphics in loop order
for FILE in "${FILES[@]}"; do

    FILENAME=$(basename "$FILE")

    if [[ "$FILENAME" != sounding_${RAW_DATETIME}_* ]]; then
        echo "  ! $FILENAME isn't stamped $RAW_DATETIME. Nothing deleted."
        exit 1
    fi

    SUFFIX=$(echo "$FILENAME" | sed -E 's/^sounding_[0-9]{8}_[0-9]{6}_([^.]*)\.png$/\1/')

    curl --fail-with-body \
      --location \
      "${BASE_URL}/api/graphics/upload/${TYPE}/${DATETIME}/${SUFFIX}" \
      --header "X-API-Key: ${WEATHER_WALL_API_KEY}" \
      --form "=@${FILE}" \
      --form "fileName=${FILENAME}" \
      --write-out "\n  + UPLOAD STATUS: http-%{http_code}\n"

done

# Every upload worked: clear soundings from older cycles
echo
echo "  + Deleting soundings older than: $DATETIME"
curl --fail-with-body \
  --location \
  --request DELETE \
  "${BASE_URL}/api/graphics/${TYPE}/${DATETIME}" \
  --header "X-API-Key: ${WEATHER_WALL_API_KEY}" \
  --write-out "  "


# Clear sounding graphics
rm -f "$STAGE_DIR"/sounding_*.png

exit $STATUS
