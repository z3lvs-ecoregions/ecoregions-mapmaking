# Map-rendering scripts

Recovered, path-cleaned copies of the tools used to make the topographic
ecoregion maps. They do not log in or upload. Large inputs — the RESOLVE
GeoPackage, Copernicus GLO-30 tiles, Natural Earth, SCAR, and REMA — are
not in this repository; pass them with flags or environment variables
(`ECOREGIONS_GPKG`, `ECOREGIONS_DATA`, `ECOREGIONS_MAPS`, `GLO30_VRT`,
`SCAR_COAST`, `V3_REMA_DEM`).

The original `world_v1` toolbox also had `reliefdem.py` (GLO-30
hillshade), `quadtex2.sh` (draped texture) and `demnpy.py` (DEM grid for
angle views). Those files were not in the recovered sidecars.

See [docs/map-making.md](../../docs/map-making.md) for map types,
projections, sources, and naming.

| Script | What it does |
| --- | --- |
| `render_relief_map.py` | Headless QGIS-style relief map of one ecoregion (flat / Zoom), Web Mercator, optional GLO-30 shade. |
| `rv3.sh` | Thin wrapper that calls `render_relief_map.py` for one named view and extent. |
| `draw_flat_outline.py` | Draws the RESOLVE outline (magenta core, dark casing, no antialiasing) on a `--no-outline` render; fills tiny interior rings. |
| `draw_admin_borders.py` | Burns Natural Earth admin-0/admin-1 lines in grey, skipping segments wholly at sea. |
| `angle_view.py` | `plan` a perspective camera, then `render` an angled terrain view with a draped outline. |
| `angle_pipe.sh` | Hook that renders an angled view once the far texture and DEM grid exist. |
| `render_polar_map.py` | Headless PyQGIS polar-stereographic (EPSG:3031) renderer for Antarctic ecoregions. |
| `finish_map.py` | Writes `credits.json`, counts outline pixels, and runs oxipng. |
| `write_map_wikitext.py` | Builds a Commons Information-template description from a title, kind, and DEM credit. |

`render_relief_map.py` and `render_polar_map.py` need a QGIS / PyQGIS
install and are meant to be run headless (`QT_QPA_PLATFORM=offscreen`).
`angle_view.py` also uses GDAL/OGR, NumPy, Shapely, SciPy, and PyVista.
Python packages are listed in `requirements.txt`.
