#!/usr/bin/env python3
"""Write a Commons Information-template file description for an ecoregion map.

The wording follows published v3 file pages: Copernicus DEM credit when a DEM
is used, maps-for-free.com for colour/water, RESOLVE Ecoregions 2017 for the
outline, CC BY 4.0, and categories for the ecoregion plus
Category:Topographic maps of ecoregions. This only writes local text.

Usage:
  python scripts/maps/write_map_wikitext.py \\
      --title "Gobi Lakes Valley Desert Steppe Ecoregion - Relief Map.png" \\
      --ecoregion "Gobi Lakes Valley Desert Steppe Ecoregion" \\
      --kind "Relief Map" --date 2026-10-11 --dem GLO-90 \\
      --out work/sheet/wikitext/
"""
from __future__ import annotations

import argparse
from pathlib import Path

DEM_NOTICES = {
    "GLO-30": (
        "Terrain and relief shading are from the Copernicus DEM GLO-30 "
        "(ESA / Copernicus, © DLR e.V. 2010-2014 and © Airbus Defence and Space "
        "GmbH 2014-2018, provided under COPERNICUS by the European Union and ESA)."
    ),
    "GLO-90": (
        "Terrain and relief shading are from the Copernicus DEM GLO-90 "
        "(ESA / Copernicus, © DLR e.V. 2010-2014 and © Airbus Defence and Space "
        "GmbH 2014-2018, provided under COPERNICUS by the European Union and ESA)."
    ),
    "maps-for-free": (
        "The relief map was sourced from maps-for-free.com (CC-0)."
    ),
    "none": "",
}

KIND_LEAD = {
    "Relief Map": "This map depicts the boundaries of the {name} (magenta outline).",
    "Relief Map Zoom": "This close-up map depicts the boundaries of the {name} (magenta outline).",
    "Relief Map Flat": "This map depicts the boundaries of the {name} (magenta outline).",
    "Relief Map Angle": (
        "This angled perspective view depicts the boundaries of the {name} "
        "(magenta outline) draped over the terrain."
    ),
    "Relief Map Angle Zoom": (
        "This angled perspective view depicts the boundaries of the {name} "
        "(magenta outline) draped over the terrain."
    ),
    "Relief Map (South Pole Projection)": (
        "This map depicts the boundaries of the {name} (magenta outline) in a "
        "polar stereographic (South Pole) projection. The polar stereographic "
        "projection is turned so north is at the top."
    ),
    "Relief Map Zoom (South Pole Projection)": (
        "This close-up map depicts the boundaries of the {name} (magenta outline) "
        "in a polar stereographic (South Pole) projection. The polar stereographic "
        "projection is turned so north is at the top."
    ),
}


def main(argv=None) -> int:
    p = argparse.ArgumentParser(description=__doc__.split("Usage:")[0].strip())
    p.add_argument("--title", required=True, help="File title, with or without File:")
    p.add_argument("--ecoregion", required=True, help="Category title without Category:")
    p.add_argument("--kind", default="Relief Map", choices=sorted(KIND_LEAD))
    p.add_argument("--date", required=True)
    p.add_argument("--dem", default="GLO-30", choices=sorted(DEM_NOTICES))
    p.add_argument("--other-versions", default="", help="File: titles separated by |")
    p.add_argument("--extra", default="", help="Extra sentence(s) appended to the description")
    p.add_argument("--out", type=Path, default=Path("work/sheet/wikitext"))
    args = p.parse_args(argv)

    title = args.title if args.title.startswith("File:") else "File:" + args.title
    name = args.ecoregion
    lead = KIND_LEAD[args.kind].format(name=name)
    dem = DEM_NOTICES[args.dem]
    parts = [lead]
    if dem:
        parts.append(dem)
    if args.dem != "maps-for-free":
        parts.append("Colour scale and water are from maps-for-free.com (CC-0).")
    parts.append("Boundary data is from Ecoregions 2017 Resolve Shapefile (CC-BY 4.0).")
    if args.extra:
        parts.append(args.extra.strip())
    desc = " ".join(parts)

    others = []
    for raw in args.other_versions.split("|"):
        raw = raw.strip()
        if not raw:
            continue
        if not raw.startswith("File:"):
            raw = "File:" + raw
        others.append(f"[[:{raw}]]")
    ov = "<br>".join(others)

    text = (
        "=={{int:filedesc}}==\n"
        "{{Information\n"
        f"|description={{{{en|1={desc}}}}}\n"
        f"|date={args.date}\n"
        "|source={{own}}\n"
        "|author=[[User:Z3lvs|Z3lvs]]\n"
        "|permission=\n"
        f"|other versions={ov}\n"
        "}}\n\n"
        "=={{int:license-header}}==\n"
        "{{cc-by-4.0|1=RESOLVE Ecoregions 2017 (Dinerstein et al.)}}\n"
        "Attribution is only required for the RESOLVE Ecoregions 2017 boundary "
        "data and the Copernicus DEM notice above; I waive any credit for my "
        "own contribution.\n\n"
        "[[Category:Topographic maps of ecoregions]]\n"
        f"[[Category:{name}]]\n"
    )
    args.out.mkdir(parents=True, exist_ok=True)
    out_path = args.out / (title[5:].rsplit(".", 1)[0] + ".txt")
    out_path.write_text(text, encoding="utf-8")
    print(out_path)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
