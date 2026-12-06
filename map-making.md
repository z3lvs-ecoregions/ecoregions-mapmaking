# How the ecoregion maps are made

This describes the maps uploaded by [User:Z3lvs](https://commons.wikimedia.org/wiki/User:Z3lvs)
to [Category:Topographic maps of ecoregions](https://commons.wikimedia.org/wiki/Category:Topographic_maps_of_ecoregions).
Figures below were counted from that category via the Commons API on
**5 December 2026** (America/New_York). The category held **2,211** files,
all uploaded by Z3lvs.

The render tools recovered here live in [scripts/maps/](../scripts/maps/).
They came from sidecar copies of the `world_v1` / `render_v3_dem.py`
pipeline (October 2026) and from a polar QGIS renderer. Some supporting
programs the wrappers call (`reliefdem.py`, `quadtex2.sh`, `demnpy.py`)
were not in those sidecars and are not in this repository. Paths that
used to point at `/workspace/z3lvs` are now command-line flags or
environment variables.

There is no locator-map series in this category, and a title search for
Z3lvs files named “Locator” returned none.

## Map types

Titles follow `<Name> Ecoregion - <kind>.png`, except as noted.

| Kind in the file name | Files in the category | What it is |
| --- | ---: | --- |
| Relief Map | 729 | Planimetric (flat) regional view, Web Mercator. A few of these are close-ups titled `(Place Focus) … Relief Map.png`. |
| Relief Map Zoom | 846 | Tighter planimetric view of the same ecoregion, same projection. |
| Relief Map Flat | 148 | Older file name for the same kind of planimetric relief map; later uploads usually drop “Flat”. |
| Relief Map Angle | 422 | Perspective view with the ecoregion outline draped on the terrain. |
| Relief Map Angle Zoom | 31 | Tighter angled view. |
| Relief Map Angle Alternate View | 9 | Angled view from a stated heading (for example “looking north-west (heading 315°)”). |
| Relief Map (South Pole Projection) | 15 | Polar stereographic (EPSG:3031) view, turned so north is at the top. |
| Relief Map Zoom (South Pole Projection) | 9 | Tighter polar-stereographic view. |

Two files use a shorter or unsuffixed title for a multi-ecoregion sheet
(for example `Orinoco Wetlands and Orinoco Delta Swamp Forests Ecoregions.png`).

Some maps in the same category are titled as a **bioregion** (for example
`Korean Peninsula Mixed Forests Bioregion - Relief Map Flat.png`). They use
the same relief style, with each member ecoregion outlined in a different
colour. Other multi-ecoregion sheets (for example `Al-Hajar Ecoregions - Relief Map Flat.png`) do the same without “Bioregion” in the title.

## Data sources

What appears on a file page depends on when the map was made.

**Boundaries (all series).** [RESOLVE Ecoregions 2017](https://ecoregions.appspot.com/)
(Dinerstein et al., CC BY 4.0), from a local shapefile or GeoPackage
(`ecoregions2017_corrected.gpkg` in the recovered scripts). Published
descriptions call this the “Ecoregions 2017 Resolve Shapefile”.

**Planimentric and angled relief, later (v3) uploads.** Terrain is hillshaded
from the **Copernicus DEM**. Pipeline credits and wrappers name
**GLO-30** (often mosaicked locally to about 90 m, `Copernicus_DSM_COG_10_…`
tiles). Some published file pages instead credit **GLO-90**. Colour, water,
and (unless replaced) administrative lines come from
[maps-for-free.com](https://maps-for-free.com/) tiles (CC0). A later step
can burn **Natural Earth 10m** admin-0 and admin-1 lines (public domain)
in grey (RGB 90,90,90) under the outline, dropping segments that lie
wholly at sea. Some ecoregions were run on a **GMTED2010** 7.5-arc-second
mean DEM instead of GLO-30 (the wrapper for the Western Siberian
Hemiboreal Forests maps is one example). Open sea can be coloured from
the GLO-30 shade (`V3_RELIEF_GLO30_SEA=1`).

**Earlier planimetric maps.** Many file pages for the older “Relief Map
Flat” series, and some focus or bioregion sheets, say only that the
relief came from maps-for-free.com (CC0) plus the RESOLVE outline — no
Copernicus DEM credit.

**Polar maps.** Published pages and the polar renderer agree on:

- projection: Antarctic Polar Stereographic, **EPSG:3031**, rotated so
  north is up
- RESOLVE 2017 ecoregion membership, applied to the **SCAR Antarctic
  Digital Database v7.11** coastline and rock outcrops (CC BY 4.0)
- relief from the **Reference Elevation Model of Antarctica (REMA)**
  (Howat et al. 2022, CC BY 4.0)
- base relief, water and ice tiles from maps-for-free.com (CC0)
- land mask and ice shelves from **Natural Earth** (public domain)
- sea-floor shading from Terrain Tiles in **Terrarium** format (Mapzen/AWS)
- an occasional ACBR (Terauds and Lee 2016) assignment where a tiny
  outcrop disagrees with RESOLVE; that is spelled out on the file page

The polar script can also hillshade an AWS Terrarium DEM on the ice and,
when enabled, use the SCAR coastline as the only coastline south of 60°S.

## Projection and framing

- **Flat and Zoom:** Web Mercator (**EPSG:3857**). Latitudes are clamped
  to about ±85° (the Web Mercator limit). Frames that cross the
  antimeridian are drawn in a Mercator with `lon_0=180` and the tile
  layers are rendered in two EPSG:3857 halves and stitched.
- **Default size** for a v3 flat pair is 2784×1704 pixels (or a close
  variant). Main margin is about 2.25 times the bounding box on the
  binding dimension; Zoom uses about 1.3. Tiles are rendered at the next
  deeper integer zoom and **downsampled** (premultiplied Lanczos). The
  renderer’s stated rule is that tiles are not upsampled, with an
  explicit, logged `--allow-upsample` exception for some close-ups.
- **Angle views:** a perspective camera over Mercator ground
  coordinates (not a second named map projection). Typical export size
  in the recovered wrappers is 3500×2050, with tilt (often 45° or 55°),
  vertical exaggeration, and field of view recorded in a JSON sidecar.
  The outline is a 3D draped polyline with constant screen width.
- **Polar:** EPSG:3031, as above.

Outline style in the v3 pipeline is a magenta core (`#FF00FF`) with a
dark casing (about 1 px of `#282828` / (40,40,40), or white casing in
some earlier default flags). Very small parts can be drawn as speck
rings or small circles rather than unreadable slivers.

## Render and export

1. **Flat pair.** `scripts/maps/rv3.sh` calls `render_relief_map.py`
   (recovered as `render_v3_dem.py`) with `V3_RELIEF_GLO30=1`. Draw
   order, when all layers are on, is: relief and ice tiles, optional
   dot fill, white Rock and Ice, ecoregion outline, water, admin.
   Wrappers often render with `--no-outline` and then run
   `draw_flat_outline.py`.
2. **Admin lines.** `draw_admin_borders.py` burns Natural Earth
   boundaries into the texture or the finished PNG, then the outline is
   redrawn on top.
3. **Angle pair.** `angle_view.py` (`plan` then `render`) drapes a
   far-field texture on a DEM grid (`demnpy.py` in the original
   toolbox). `angle_pipe.sh` is the hook.
4. **Polar pair.** `render_polar_map.py` is a headless PyQGIS script
   (`QT_QPA_PLATFORM=offscreen`). It expects SCAR, REMA, and Natural
   Earth inputs via environment variables.
5. **Finish.** `finish_map.py` writes a `*.credits.json` sidecar,
   checks that the PNG is RGB, counts outline-core and casing pixels,
   and runs **oxipng** (`-o 3 --strip safe`).

## Quality checks

- **Ring fix.** Interior rings of the RESOLVE polygon smaller than
  `1e-3` square degrees are filled so the outline draws as one closed
  line, not as detached loops around tiny holes. Larger holes (for
  example a real enclave) are kept. Glacier holes that are mostly Rock
  and Ice can have their cyan ring omitted (`--hole-outline auto`).
- **Count check.** After drawing the outline, the finish script counts
  pixels of the core colour and of the casing and stores them under
  `check` in `credits.json`. A zero or implausible count means the
  outline did not land on the image.
- **RGB and compression.** Finished files are RGB (no alpha) and
  losslessly compressed with oxipng. The renderer records whether an
  upsample exception was used; ordinary tile sampling is downsample-only.
  Nothing in these scripts applies AI upscaling.

## Naming and file descriptions

A typical v3 set for one ecoregion is:

- `Name Ecoregion - Relief Map.png`
- `Name Ecoregion - Relief Map Zoom.png`
- `Name Ecoregion - Relief Map Angle.png`
- and, when made, `… Angle Zoom.png` or `… Angle Alternate View.png`

Polar maps append `(South Pole Projection)`. Focus maps put the place in
parentheses at the front of the title. Related views are linked in
`|other versions=` on the Commons file page.

`scripts/maps/write_map_wikitext.py` writes an Information template in
the form used on the published pages: English description, date,
`{{own}}`, author [[User:Z3lvs|Z3lvs]], `{{cc-by-4.0|1=RESOLVE
Ecoregions 2017 (Dinerstein et al.)}}`, a note that attribution is
required for the RESOLVE (and Copernicus, when used) sources, and
categories `Topographic maps of ecoregions` plus the ecoregion
(or bioregion) category.

## Licence on Commons

File pages credit RESOLVE Ecoregions 2017 under CC BY 4.0. When a
Copernicus DEM is used, the ESA / DLR / Airbus notice above is included.
maps-for-free.com content is credited as CC0. The uploader’s own
contribution is typically waived.
