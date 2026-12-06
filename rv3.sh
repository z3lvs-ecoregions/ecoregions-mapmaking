#!/bin/bash
# Render a flat (planimetric) GLO-30 relief view with render_relief_map.py.
# Usage: rv3.sh ECO TITLE OUTDIR VARIANT WxH EXTENT
# Environment: ECOREGIONS_GPKG, ECOREGIONS_DATA, ECOREGIONS_MAPS, GLO30_VRT
set -euo pipefail
ECO=$1 TITLE=$2 OUTDIR=$3 VARIANT=$4 SIZE=$5 EXTENT=$6
export QT_QPA_PLATFORM="${QT_QPA_PLATFORM:-offscreen}"
export V3_EXTENT_NOFIT="${V3_EXTENT_NOFIT:-1}"
export V3_RELIEF_GLO30="${V3_RELIEF_GLO30:-1}"
MAPS_DIR="$(cd "$(dirname "$0")" && pwd)"
cd "$OUTDIR"
python3 "$MAPS_DIR/render_relief_map.py" \
  --id "$ECO" --title "$TITLE" --outdir . --color cyan --casing dark \
  --fill dots --tint-alpha 0 --dots off --fix-sea-streaks \
  --color-hex '#FF00FF' --casing-hex '#FFFFFF' --casing-px 1.5 \
  --line-width 4.4 --dot-grid --dot-size 3.5 --dot-spacing 22 \
  --dot-inset 6 --dot-halo auto-map --dot-halo-px 0.75 --dot-halo dark \
  --merge-px 6 --png-rgb --no-outline \
  --size "$SIZE" --extent="$EXTENT" --extent-zoom="$EXTENT" --variant "$VARIANT"
