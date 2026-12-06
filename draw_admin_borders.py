#!/usr/bin/env python3
"""Burn Natural Earth admin-0 and admin-1 lines into a finished map PNG.

Segments that lie wholly at sea (they do not intersect a land buffer) are
dropped. Magenta outline and dark-casing pixels already on the map are left
untouched. Writes a sidecar <out>.borders.json with segment counts.

Usage:
  python scripts/maps/draw_admin_borders.py MAP.png OUT.png 3 --data-dir /path/to/ne
"""
from __future__ import annotations

import argparse
import json
import os
from pathlib import Path

import geopandas as g
import numpy as np
import pandas as pd
from PIL import Image, ImageDraw


def main(argv=None) -> int:
    p = argparse.ArgumentParser(description=__doc__.split("Usage:")[0].strip())
    p.add_argument("src")
    p.add_argument("out")
    p.add_argument("linewidth", type=float)
    p.add_argument(
        "--data-dir",
        default=os.environ.get("ECOREGIONS_DATA", "data"),
        help="Directory with Natural Earth 10m land and boundary shapefiles",
    )
    p.add_argument("--admin0", default="ne_10m_admin_0_boundary_lines_land.shp")
    p.add_argument("--admin1", default="ne_10m_admin_1_states_provinces_lines.shp")
    p.add_argument("--land", default="ne_10m_land.shp")
    p.add_argument("--land-buffer-m", type=float, default=500)
    args = p.parse_args(argv)

    data = Path(args.data_dir)
    info = json.load(open(args.src + ".json", encoding="utf-8"))
    x0, y0, x1, y1 = info["extent"]
    im = Image.open(args.src).convert("RGB")
    a = np.asarray(im)
    H, W = a.shape[:2]
    prot = (a == (255, 0, 255)).all(2) | (a == 40).all(2)

    def find(name: str) -> Path:
        direct = data / name
        if direct.exists():
            return direct
        # also accept files in subfolders
        matches = list(data.rglob(name))
        if not matches:
            raise SystemExit(f"missing {name} under {data}")
        return matches[0]

    layers = [
        g.read_file(find(args.admin0)).to_crs(3857).clip((x0, y0, x1, y1)).assign(layer="admin0"),
        g.read_file(find(args.admin1)).to_crs(3857).clip((x0, y0, x1, y1)).assign(layer="admin1"),
    ]
    d = pd.concat(layers)
    land = g.read_file(find(args.land), bbox=None).to_crs(3857).union_all().buffer(args.land_buffer_m)
    sea = ~d.geometry.intersects(land)
    dropped = int(sea.sum())
    d = d[~sea]
    scale = 4
    mask = Image.new("L", (W * scale, H * scale))
    dr = ImageDraw.Draw(mask)
    for geom in d.geometry.explode(index_parts=False):
        if geom.geom_type != "LineString":
            continue
        pts = [
            ((x - x0) / (x1 - x0) * W * scale, (y1 - y) / (y1 - y0) * H * scale)
            for x, y in geom.coords
        ]
        dr.line(pts, fill=255, width=round(args.linewidth * scale), joint="curve")
    alpha = np.asarray(mask.resize((W, H), Image.LANCZOS)).astype(float)[..., None] / 255
    out = (a * (1 - alpha) + np.array([90, 90, 90]) * alpha).round().astype(np.uint8)
    out[prot] = a[prot]
    Image.fromarray(out).save(args.out)
    rec = dict(
        admin0_segments=int((d.layer == "admin0").sum()),
        admin1_segments=int((d.layer == "admin1").sum()),
        px=int((alpha[..., 0] > 0.5).sum()),
        lw=args.linewidth,
        dropped_admin_wholly_at_sea=dropped,
    )
    Path(args.out + ".borders.json").write_text(json.dumps(rec, indent=1), encoding="utf-8")
    print(args.out, json.dumps(rec))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
