#!/usr/bin/env bash
# Focuses one pass over Tokyo on the fixed grid of the time series; see docs/insar.md.
#
#   scripts/insar_tokyo.sh L0B.h5 ORBIT.xml POINTING.xml [TEC.json]
#
# writes $OUT/<date>_HH.{c64,coverage,txt,png}. All else is the same for every date, and has to
# be. Afterwards the L0B is not needed any more. An interrupted run goes on when repeated.
#
# ORBIT is a POE or MOE file, POINTING a PRP or NRP file for the L-band radar (_L_PR_), both of
# the date. TEC is NISAR's file of the date: give it for all dates or for none.
#
# Environment: OUT, ANC (calibration files), DEM, GEOID, BOX, SPACING, CHANNEL,
# BACKEND (vulkan or cpu), NISAR_BP (the program, built with --release --features hdf5).
set -euo pipefail

if [ $# -lt 3 ] || [ $# -gt 4 ]; then
    sed -n '2,16s/^# \{0,1\}//p' "$0" >&2
    exit 2
fi
l0b=$1 orbit=$2 pointing=$3 tec=${4:-}

OUT=${OUT:-/data/out/insar/tokyo}
ANC=${ANC:-/data/anc}
DEM=${DEM:-/data/out/tokyo/dem/cop30_tokyo.tif}
GEOID=${GEOID:-/data/out/tokyo/dem/egm2008_kanto.tif}
BOX=${BOX:-35.60,139.74,35.68,139.84}
SPACING=${SPACING:-0.00004}
CHANNEL=${CHANNEL:-A/HH}
BACKEND=${BACKEND:-vulkan}
NISAR_BP=${NISAR_BP:-$(dirname "$0")/../target/release/nisar-bp}

name=$(basename "$l0b")
if [[ ! $name =~ _([0-9]{8})T([0-9]{6})_ ]]; then
    echo "$name has no date" >&2
    exit 1
fi
date=${BASH_REMATCH[1]} start=${BASH_REMATCH[1]}${BASH_REMATCH[2]}

for f in "$l0b" "$orbit" "$pointing" ${tec:+"$tec"} "$DEM" "$GEOID"; do
    [ -r "$f" ] || { echo "cannot read $f" >&2; exit 1; }
done
[[ $(basename "$pointing") == *_L_PR_* ]] || { echo "$pointing is not for the L band" >&2; exit 1; }
# The last two times in the names of these files are the span they cover.
for f in "$orbit" "$pointing" ${tec:+"$tec"}; do
    [[ $(basename "$f") =~ _([0-9]{8})T([0-9]{6})_([0-9]{8})T([0-9]{6})(_s[0-9]+)?\.[a-z]+$ ]] || continue
    if [[ $start < ${BASH_REMATCH[1]}${BASH_REMATCH[2]} || $start > ${BASH_REMATCH[3]}${BASH_REMATCH[4]} ]]; then
        echo "$f does not cover $start" >&2
        exit 1
    fi
done

mkdir -p "$OUT"
output=$OUT/${date}_${CHANNEL#*/}
if [ -e "$output.txt" ]; then
    echo "$output is there already"
    exit 0
fi

"$NISAR_BP" focus --input "$l0b" --channel "$CHANNEL" \
    --orbit "$orbit" --attitude "$pointing" ${tec:+--tec "$tec" --iono-azimuth off} \
    --ext-cal "$ANC/NISAR_LSAR_EXT_CAL_20250730T000000_05.yaml" \
    --antenna-pattern "$ANC/NISAR_ANTPAT_20231129T093104_01.h5" \
    --int-cal "$ANC/NISAR_LSAR_INT_CAL_20250730T000000_04.h5" \
    --rfi off --caltone on --doppler attitude --troposphere on \
    --box "$BOX" --spacing "$SPACING" --dem "$DEM" --geoid "$GEOID" \
    --backend "$BACKEND" --resume --output "$output"
echo "done: $output; $name can be deleted"
