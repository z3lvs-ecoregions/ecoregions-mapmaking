#!/bin/bash
# Plan/render hook for an angled view.
# Usage: angle_pipe.sh PLAN.json TEXDIR TAG DEMNPY_RES MAXMESH OUT.png [extra angle_view.py args]
# Expects demnpy.py and a far-texture PNG already in TEXDIR, or a previously
# built dem_$TAG.npy. The texture builder (quadtex2.sh) and demnpy.py are
# part of the original world_v1 toolbox and are not in this repository.
set -euo pipefail
plan=$1; td=$2; tag=$3; dn=$4; mm=$5; out=$6; shift 6
MAPS_DIR="$(cd "$(dirname "$0")" && pwd)"
read -r x0 y0 x1 y1 W H < <(python3 -c "import json;p=json.load(open('$plan'));print(*p['far_extent'],*p['far_size'])")
if [ ! -s "$td/far.png" ]; then
  echo "missing $td/far.png (build the draped texture first)" >&2
  exit 1
fi
if [ ! -s "dem_$tag.npy" ]; then
  if ! command -v python3 >/dev/null; then exit 1; fi
  if [ -f "$MAPS_DIR/demnpy.py" ]; then
    python3 "$MAPS_DIR/demnpy.py" "$td/far.png.json" "$dn" "dem_$tag.npy"
  else
    echo "missing dem_$tag.npy and demnpy.py" >&2
    exit 1
  fi
fi
export QT_QPA_PLATFORM="${QT_QPA_PLATFORM:-offscreen}"
python3 "$MAPS_DIR/angle_view.py" render --plan "$plan" --far "$td/far.png" \
  --dem "dem_$tag.npy" --maxmesh "$mm" --out "$out" "$@"
