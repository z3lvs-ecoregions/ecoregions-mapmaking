# Ecoregion Maps

Topographic relief maps of terrestrial ecoregions, made for
[Wikimedia Commons](https://commons.wikimedia.org/) by
[User:Z3lvs](https://commons.wikimedia.org/wiki/User:Z3lvs).
They are collected in
[Category:Topographic maps of ecoregions](https://commons.wikimedia.org/wiki/Category:Topographic_maps_of_ecoregions).

As of 5 December 2026 (America/New_York), that category holds **2,211**
files, all uploaded by Z3lvs. The usual set for one ecoregion is a
planimetric Relief Map and a Zoom, often with an angled view.
Antarctic ecoregions also have a South Pole (polar stereographic) pair.

This repository holds the render scripts and a description of how the
maps are made. The pipeline is run with help from [Grok Bot](https://grok.com/)
agents. Large inputs (RESOLVE boundaries, Copernicus DEM tiles, Natural
Earth, SCAR, and REMA) are not included; they are passed in at render
time.

## Map types

Counted from the Commons category on 5 December 2026 (America/New_York):

| Kind in the file name | Files | What it is |
| --- | ---: | --- |
| Relief Map | 729 | Planimetric (flat) regional view, Web Mercator. A few are close-ups titled `(Place Focus) … Relief Map.png`. |
| Relief Map Zoom | 846 | Tighter planimetric view of the same ecoregion. |
| Relief Map Flat | 148 | Older file name for the same kind of planimetric relief map; later uploads usually drop “Flat”. |
| Relief Map Angle | 422 | Perspective view with the ecoregion outline draped on the terrain. |
| Relief Map Angle Zoom | 31 | Tighter angled view. |
| Relief Map Angle Alternate View | 9 | Angled view from a stated heading. |
| Relief Map (South Pole Projection) | 15 | Polar stereographic (EPSG:3031) view, turned so north is at the top. |
| Relief Map Zoom (South Pole Projection) | 9 | Tighter polar-stereographic view. |

Two files use a shorter or unsuffixed title for a multi-ecoregion sheet.
Some maps in the same category show a whole bioregion, with each member
ecoregion outlined in a different colour.

## How the maps are made

The full account — data sources, projections, render steps, outline
checks, naming, and Commons file descriptions — is in
[docs/map-making.md](docs/map-making.md).

In brief: later (v3) planimetric and angled maps hillshade a Copernicus
DEM (GLO-30 in the pipeline; some published pages credit GLO-90), drape
colour and water from [maps-for-free.com](https://maps-for-free.com/)
(CC0), and draw the ecoregion outline from
[RESOLVE Ecoregions 2017](https://ecoregions.appspot.com/) (CC BY 4.0).
Natural Earth 10m admin lines can be burned in underneath. Polar maps
use EPSG:3031, the SCAR Antarctic Digital Database, and REMA relief.
Finished PNGs are checked for outline pixels and compressed with oxipng.

## Scripts

The tools are in [scripts/maps/](scripts/maps/). See
[scripts/maps/README.md](scripts/maps/README.md).

| Script | What it does |
| --- | --- |
| `render_relief_map.py` / `rv3.sh` | Flat and Zoom relief maps in Web Mercator. |
| `draw_flat_outline.py` | Magenta RESOLVE outline on a finished render; fills tiny interior rings. |
| `draw_admin_borders.py` | Natural Earth admin lines, skipping segments wholly at sea. |
| `angle_view.py` / `angle_pipe.sh` | Perspective terrain views with a draped outline. |
| `render_polar_map.py` | Polar-stereographic (EPSG:3031) maps for Antarctic ecoregions. |
| `finish_map.py` | Credits sidecar, outline pixel-count check, and oxipng. |
| `write_map_wikitext.py` | Commons Information-template description for a map. |

## License

Code is under the [MIT License](LICENSE). Maps already published on
Wikimedia Commons keep the licenses stated on their file pages.
