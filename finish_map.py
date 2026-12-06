#!/usr/bin/env python3
"""Write credits.json, run the outline pixel-count check, and compress with oxipng.

The check opens each finished RGB PNG, counts pixels of the outline core
colour and of the dark casing (default #FF00FF and #282828 / (40,40,40)),
and records those counts. It does not upload anything.

Usage:
  python scripts/maps/finish_map.py DIR "Title Ecoregion" ECO_ID \\
      --vrt glo30_region.vrt --views "Relief Map" "Relief Map Zoom"
"""
from __future__ import annotations

import argparse
import json
import subprocess
from pathlib import Path

import numpy as np
from PIL import Image

COP_NOTICE = (
    "Copernicus DEM GLO-30 (ESA / Copernicus, (c) DLR e.V. 2010-2014 and "
    "(c) Airbus Defence and Space GmbH 2014-2018, provided under COPERNICUS "
    "by the European Union and ESA; local cached tiles via {vrt})"
)


def parse_hex(s: str) -> tuple[int, int, int]:
    s = s.lstrip("#")
    return tuple(int(s[i : i + 2], 16) for i in (0, 2, 4))  # type: ignore[return-value]


def main(argv=None) -> int:
    p = argparse.ArgumentParser(description=__doc__.split("Usage:")[0].strip())
    p.add_argument("directory")
    p.add_argument("title")
    p.add_argument("eco_id", type=int)
    p.add_argument("--vrt", default="GLO30.vrt")
    p.add_argument("--note", default="")
    p.add_argument("--views", nargs="+", default=["Relief Map", "Relief Map Zoom"])
    p.add_argument("--core-hex", default="#FF00FF")
    p.add_argument("--casing-rgb", default="40,40,40")
    p.add_argument("--oxipng", action="store_true", default=True)
    p.add_argument("--no-oxipng", action="store_false", dest="oxipng")
    args = p.parse_args(argv)

    core = np.array(parse_hex(args.core_hex))
    casing = np.array([int(x) for x in args.casing_rgb.split(",")])
    base = Path(args.directory)
    cop = COP_NOTICE.format(vrt=args.vrt)

    for view in args.views:
        png = base / f"{args.title} - {view}.png"
        sidecar = Path(str(png) + ".json")
        info = json.loads(sidecar.read_text()) if sidecar.exists() else {}
        im = Image.open(png)
        if im.mode != "RGB":
            raise SystemExit(f"{png} is {im.mode}, expected RGB")
        arr = np.asarray(im)
        n_core = int((arr == core).all(2).sum())
        n_case = int((arr == casing).all(2).sum())
        if view.startswith("Relief Map") and "Angle" not in view:
            sources = [
                cop + f", hillshaded (reliefdem.py) at {info.get('m_per_px')} m/px Mercator",
                "Water and admin lines: maps-for-free.com tiles (CC0)",
                "Outline: RESOLVE Ecoregions 2017 (CC-BY 4.0)",
            ]
        else:
            sources = [
                cop + f"; 3D mesh {info.get('mesh')}",
                "Texture: "
                + (info.get("tex_sources") or "GLO-30 hillshade + maps-for-free.com water/admin lines (CC0)"),
                "Outline: RESOLVE Ecoregions 2017 (CC-BY 4.0)",
            ]
        credits = dict(
            image=png.name,
            version="v3",
            eco_id=args.eco_id,
            size=list(im.size),
            elevation_sources=sources,
            notes=args.note,
            check=dict(mode=im.mode, px_core=n_core, px_casing=n_case),
        )
        Path(str(png.with_suffix("")) + ".credits.json").write_text(
            json.dumps(credits, indent=1), encoding="utf-8"
        )
        before = png.stat().st_size
        if args.oxipng:
            subprocess.run(["oxipng", "-o", "3", "--strip", "safe", "-q", str(png)], check=True)
        after = png.stat().st_size
        print(
            f"{view}: {im.size[0]}x{im.size[1]} RGB px_core={n_core} "
            f"px_casing={n_case} {before/1e6:.1f}->{after/1e6:.1f} MB"
        )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
