#!/usr/bin/env python3
"""STYLE v3 TEST copy (render_polar_v3.py): args OUTDIR ECO_ID "TITLE" [main|zoom]. Ice shelves from Natural Earth 10m
antarctic ice shelves (PD) in an ice colour (no seams; replaces the Ross gap fill), hillshade (AWS Terrarium DEM) on ice, v3 borders,
dark-navy outline with white casing ON TOP. Original:
Render ECO_ID 134 Transantarctic Mountains tundra in Antarctic Polar Stereographic (EPSG:3031).
maps-for-free XYZ tiles reprojected on the fly by QGIS (fixed tile zoom, 2x oversampled, Lanczos down).
Tiles stop at 85.0511S (Web Mercator limit); the cap poleward of that is filled white (same as the Rock and Ice fill).
Style v1: magenta #FF00FF + black casing, dots in line colour, Antarctic speck emphasis x1.6 (casing 2.5 px), Rock and Ice white,
city removal on. Draw order bottom->top: Relief, Ice, polar-cap fill | dots | Rock and Ice | casing+outline | Water | Admin.
2026-10-17: Rock and Ice fill, Ice tiles and the ice recolour are kept OUT of every Antarctic ecoregion polygon (drawn under them)."""
import os, sys, json, math, time
os.environ.setdefault('QT_QPA_PLATFORM', 'offscreen')
import numpy as np
from scipy import ndimage as ndi
from PIL import Image
import shapely
from shapely.geometry import box, Polygon, mapping
from shapely.ops import transform as stransform, unary_union
import pyproj
from osgeo import ogr; ogr.UseExceptions()
sys.path.insert(0, os.environ.get('ECOREGIONS_MAPS', os.path.dirname(os.path.abspath(__file__))))
try:
    import render_ecoregion as R
except ImportError:
    R = None  # optional shared helpers; this file is otherwise self-contained for QGIS rendering
from qgis.core import (QgsApplication, QgsVectorLayer, QgsRasterLayer, QgsFeature, QgsGeometry, QgsMapSettings,
    QgsMapRendererParallelJob, QgsCoordinateReferenceSystem, QgsRectangle, QgsProject, QgsFillSymbol,
    QgsSingleSymbolRenderer, QgsSimpleMarkerSymbolLayer, QgsMarkerSymbol, QgsPointPatternFillSymbolLayer,
    QgsSimpleLineSymbolLayer, Qgis)
from qgis.PyQt.QtCore import QSize, Qt
from qgis.PyQt.QtGui import QColor, QImage

GPKG = os.environ.get('ECOREGIONS_GPKG', 'ecoregions2017_corrected.gpkg')
OUT, ECO, TITLE = sys.argv[1], int(sys.argv[2]), sys.argv[3]
KINDS = sys.argv[4:]
SCALE = float(os.environ.get('V3_SCALE', '1'))   # opt-in export-size multiplier (2026-10-17 test): same frame/ground, more px; widths scale with it
W, H = int(round(2784 * SCALE)), int(round(1704 * SCALE))
if os.environ.get('V3_SIZE'): W, H = (int(v) for v in os.environ['V3_SIZE'].lower().split('x'))   # opt-in (2026-10-17 export-size test): output px override for a crop window at a given V3_SCALE (pair with V3_EXTENT_*); default unchanged
OS = float(os.environ.get('V3_OS', '1.5'))
_OSSH = int(os.environ.get('PROD_OS_SHIFT', '0') or 0)   # 05:0x scheduler can't start an exclusive retry below 1.5: shift n steps down the 1.5/1.25/1.0 chain (output px and ring width unchanged: OS is internal)
if _OSSH > 0 and OS in (1.5, 1.25, 1.0): OS = [1.5, 1.25, 1.0][min(2, [1.5, 1.25, 1.0].index(OS) + _OSSH)]; print('OS shift ->', OS, flush=True)   # oversampling; 1.5 keeps the peak well under ~7 GB (2.0 peaked at 6.2 GB)
WO, HO = int(round(W * OS)), int(round(H * OS))
EMPH, CAS = 1.0, 1.0
# 2026-10-17 standing Antarctic style (Art Critic / Z3lvs): fluorescent magenta #FF00FF, 1 px dark casing #1A1A1A (white casing vanishes on ice); was navy (16,42,140) + 1.5 px white
LINE_RGB, CASE_RGB = (255, 0, 255), (26, 26, 26)
_hx = lambda h: tuple(int(h.lstrip('#')[i:i + 2], 16) for i in (0, 2, 4))
if os.environ.get('V3_LINE_HEX'): LINE_RGB = _hx(os.environ['V3_LINE_HEX'])     # blueprint overrides; defaults unchanged
if os.environ.get('V3_CASING_HEX'): CASE_RGB = _hx(os.environ['V3_CASING_HEX'])
if os.environ.get('V3_CASING_PX'): CAS = float(os.environ['V3_CASING_PX'])
PATCH_ALPHA = int(os.environ.get('V3_PATCH_FILL_ALPHA', '70'))   # 0 = no patch fill
ICE_RGB, SHELF_RGB = np.array([236., 242., 248.]), np.array([226., 236., 246.])
LW = float(os.environ['V3_LW']) if os.environ.get('V3_LW') else 4.4 + 1.1 * int(os.environ.get('V3_LW_STEPS', '0'))   # V3_LW_STEPS: +1.1 px per step; v3 family weight: same core width as the Mercator v3 maps (render_v3 auto rule gives 4.4 px at 2784x1704)
LW *= SCALE; CAS *= SCALE
MERC_LIM = 85.05112878
# 2026-10-17 'one coastline' + neutral-rock rulings (Art Critic Bot / v3_wonky QA): south of 60°S the SCAR ADD v7.11 coastline (CC BY 4.0)
# is the only coastline: ice painted to SCAR's ice front (land+rumple+ice shelf+ice tongue), tile ice / Rock-and-Ice fill / NE land beyond it
# repainted as sea, the maps-for-free Admin-tile coastline replaced there by the SCAR line in the same grey; SCAR ice shelf/tongue in the
# (cooler) shelf white. All exposed rock in one neutral grey-brown (no green on polar maps): SCAR rock outcrops outside the ecoregions
# (plain fill, no outline), tile rock colours inside the ecoregions recoloured (tile luminance kept as shading). Default OFF (opt-in, pending Z3lvs approval): V3_ANTARCTIC_FIX=1 enables both;
# V3_SCAR_COAST=0 / V3_ROCK_NEUTRAL=0 restore the previous behaviour. North of 60°S nothing changes (OSM-only rule, PLAN §1b).
SCAR_COAST_DEFAULT = os.environ.get('SCAR_COAST', 'add_coastline_high_res_polygon_v7_11.shp')
SCAR_ROCK_DEFAULT = os.environ.get('SCAR_ROCK', 'add_rock_outcrop_high_res_polygon_v7_11.gpkg')
ROCK_RGB = np.array([180., 148., 132.])   # the maps-for-free relief tiles' neutral grey-brown (mode of the grey-brown band sampled in the Adélie main)
if os.environ.get('V3_ROCK_HEX'): ROCK_RGB = np.array([float(int(os.environ['V3_ROCK_HEX'].lstrip('#')[i:i + 2], 16)) for i in (0, 2, 4)])
def _scar_parts(path, bb, field=None):
    _d = ogr.Open(path); _L = _d.GetLayer(0); _L.SetSpatialFilterRect(*bb.bounds); out_ = []
    for f_ in _L:
        g_ = shapely.make_valid(shapely.from_wkb(bytes(f_.GetGeometryRef().ExportToWkb())))
        if g_.intersects(bb): out_.append((f_.GetField(field) if field else None, g_.intersection(bb)))
    del _d; return out_
def scar_coast(path, bb, close_m=1.0):   # EPSG:3031 -> (all = land+rumple+ice shelf+ice tongue, floating = ice shelf+ice tongue)
    # close_m: morphological closing (buffer +r/-r) -> dissolves the shared edges of the ADD tiles and closes rifts/inlets narrower than
    # ~2r (default r = 0.75 output px), which otherwise draw coastline strokes INSIDE the ice at map scale
    p_ = _scar_parts(path, bb, 'surface'); r_ = max(1.0, close_m)
    # 06:0x executor: memory fix. The closing buffer of a huge high-res coast (126 std main: 2.5 M vertices) needed > 9 GB and OOM-killed the
    # render at every V3_OS. Above V3_SCAR_SIMPLIFY_MINV vertices (default 1 M; smaller frames stay byte-identical) the parts are simplified
    # first at r/4 (~0.19 output px, invisible): 126 std main 2.5 M -> 0.11 M vertices, peak ~0.5 GB, 8 s.
    import os as _os
    if sum(shapely.get_num_coordinates(g_) for _, g_ in p_) > int(_os.environ.get('V3_SCAR_SIMPLIFY_MINV', '1000000')):
        p_ = [(s_, shapely.make_valid(shapely.simplify(g_, r_ / 4.0))) for s_, g_ in p_]; print('SCAR_COAST simplified at', round(r_ / 4.0, 1), 'm (vertex count above V3_SCAR_SIMPLIFY_MINV)', flush=True)
    a_ = unary_union([g_ for _, g_ in p_]).buffer(r_, join_style=2).buffer(-r_, join_style=2)
    f_ = unary_union([g_ for s_, g_ in p_ if s_ in ('ice shelf', 'ice tongue')]).buffer(r_, join_style=2).buffer(-r_, join_style=2).intersection(a_)
    return a_, f_
def scar_rock(path, bb):
    return unary_union([g_ for _, g_ in _scar_parts(path, bb)]).buffer(0)
ICE_Z = 5
qa = QgsApplication([], False); qa.initQgis()
to3031 = pyproj.Transformer.from_crs(4326, 3031, always_xy=True).transform

def feat(eco):
    ds = ogr.Open(GPKG); L = ds.GetLayer(0); L.SetAttributeFilter(f'ECO_ID={eco}')
    f = L.GetNextFeature(); return shapely.from_wkb(bytes(f.GetGeometryRef().ExportToWkb())), {k: f.GetField(k) for k in ('ECO_NAME', 'BIOME_NAME', 'REALM')}
g4326, attrs = feat(ECO)
g = shapely.make_valid(stransform(to3031, g4326))
g = unary_union([p for p in getattr(g, 'geoms', [g]) if p.area > 0]).buffer(1, join_style=2).buffer(-1, join_style=2)  # dissolve the 180-deg seam
# 2026-10-17 ACB orientation ruling (opt-in; default = plain EPSG:3031, unchanged): pole at the top, ocean below, the meridian through the
# ecoregion's centre straight up the page. Implemented as polar stereographic with lon_0 = Lc - 180 (same datum / true-scale latitude as 3031,
# so it is an exact rotation of 3031 about the pole). V3_ROTATE=central -> Lc = bearing of the area centroid of the drawn boundary
# (RESOLVE + V3_ADD_OUTCROPS) seen from the pole; V3_ROTATE_CENTRE_LON=<deg> overrides Lc. Every EPSG:3031 input gpkg is rotated on load.
ROT = 0.0; PROJ = None; CENTRE_LON = None; NORTHUP = False
from shapely import affinity as _aff
def _gpkg_union(path):
    _d = ogr.Open(path); u = unary_union([shapely.make_valid(shapely.from_wkb(bytes(f_.GetGeometryRef().ExportToWkb()))) for f_ in _d.GetLayer()]).buffer(0); del _d; return u
def rot3031(geom):   # EPSG:3031 geometry -> render CRS (identity when not rotating)
    return geom if ROT == 0.0 else _aff.rotate(geom, ROT, origin=(0, 0), use_radians=False)
def rotvec(dx, dy):   # EPSG:3031 offset vector -> render CRS
    a = math.radians(ROT); return dx * math.cos(a) - dy * math.sin(a), dx * math.sin(a) + dy * math.cos(a)
if os.environ.get('V3_ROTATE') == 'central' or os.environ.get('V3_ROTATE_CENTRE_LON'):
    if os.environ.get('V3_ROTATE_CENTRE_LON'): CENTRE_LON = float(os.environ['V3_ROTATE_CENTRE_LON'])
    else:
        _gc = unary_union([g, _gpkg_union(os.environ['V3_ADD_OUTCROPS'])]) if os.environ.get('V3_ADD_OUTCROPS') else g
        CENTRE_LON = math.degrees(math.atan2(_gc.centroid.x, _gc.centroid.y)); del _gc
    NORTHUP = os.environ.get('V3_POLAR_NORTHUP', '0') not in ('0', 'off', '')   # 02:5x Z3lvs: north up / east right at the frame centre (lon_0 = Lc; = 180 deg turn of the old frame)
    _lon0 = ((CENTRE_LON - (0 if NORTHUP else 180)) + 180) % 360 - 180
    ROT = _lon0   # shapely CCW degrees: a point at bearing L moves to bearing L - ROT (old: centre -> 180 = straight down = pole above; north-up: centre -> 0 = straight up)
    PROJ = f'+proj=stere +lat_0=-90 +lat_ts=-71 +lon_0={_lon0:.6f} +x_0=0 +y_0=0 +datum=WGS84 +units=m +no_defs'
    to3031 = pyproj.Transformer.from_crs(4326, PROJ, always_xy=True).transform   # name kept: 'to the render CRS'
    g = rot3031(g)
    print('ROTATE centre_lon', round(CENTRE_LON, 3), 'lon_0', round(_lon0, 3), flush=True)
ri4326, _ = feat(0)
ri4326 = ri4326.intersection(box(-180, -90, 180, -55))
ri = shapely.make_valid(stransform(to3031, ri4326)).buffer(0)
del ri4326; import gc; gc.collect()   # the global RESOLVE Rock and Ice polygon is large; keep only the Antarctic part in 3031
cap = Polygon([to3031(lon, -MERC_LIM + 0.02) for lon in np.linspace(-180, 180, 721)])  # 0.02 deg overlap onto the last tile row
# 2026-10-17 STANDING LAYERING RULE (Z3lvs): the rock/ice layers (RESOLVE 'Rock and Ice' white fill, maps-for-free Ice tiles and the
# white->hillshaded-ice recolour) are always drawn UNDER every Antarctic ecoregion: inside any Antarctic ecoregion polygon the relief shows.
def _antarctic_ecos():
    ds = ogr.Open(GPKG); L = ds.GetLayer(0); L.SetAttributeFilter("REALM = 'Antarctica' AND ECO_ID <> 0"); out = []
    for f in L:
        gg = shapely.make_valid(shapely.from_wkb(bytes(f.GetGeometryRef().ExportToWkb()))).intersection(box(-180, -90, 180, -55))
        if not gg.is_empty: out.append(shapely.make_valid(stransform(to3031, gg)))
    return unary_union(out).buffer(0)
ECOS = unary_union([_antarctic_ecos(), g]).buffer(0)
_VR = os.environ.get('V3_RING_VISIBLE_ROCK', '0') not in ('', '0', 'off')   # 2026-10-18 visible-rock outline (shared visrock.py, as antarctic_v3)
G_RES = g; OTH_RES = None
if _VR:
    _ds = ogr.Open(GPKG); _L = _ds.GetLayer(0); _L.SetAttributeFilter(f"REALM = 'Antarctica' AND ECO_ID <> 0 AND ECO_ID <> {int(ECO)}"); OTH_RES = []
    for _f in _L:
        _gg = shapely.make_valid(shapely.from_wkb(bytes(_f.GetGeometryRef().ExportToWkb()))).intersection(box(-180, -90, 180, -55))
        for _nc in os.environ.get('V3_RING_NEIGHBOUR_CUT', '').split(';'):   # 04:1x blueprint: e.g. '129:-64,-63.5,-53,-60.5' = ignore 129 on the South Shetlands (127's rock)
            if _nc.strip() and int(_nc.split(':')[0]) == int(_f.GetField('ECO_ID')): _gg = _gg.difference(box(*[float(v) for v in _nc.split(':')[1].split(',')]))
        if not _gg.is_empty: OTH_RES.append(shapely.make_valid(stransform(to3031, _gg)))
    del _ds
ADDED = None
if os.environ.get('V3_ADD_OUTCROPS'):   # QA only: extra outcrop polygons (EPSG:3031 gpkg) merged into this ecoregion's boundary
    ADDED = rot3031(_gpkg_union(os.environ['V3_ADD_OUTCROPS']))
    g = unary_union([g, ADDED]).buffer(0); ECOS = unary_union([ECOS, ADDED]).buffer(0)
BSET = None
if os.environ.get('V3_BOUNDARY_SET'):   # opt-in (2026-10-17 coast-flush, variant B): QA until Z3lvs approves
    _bs = {}; _bfiles = []
    for _bp in os.environ['V3_BOUNDARY_SET'].split(':'):   # 2026-10-17 production: a gpkg, a ':'-list, or a directory (every *.gpkg directly in it, e.g. boundary_b/per_eco/)
        _bfiles += sorted(os.path.join(_bp, _n) for _n in os.listdir(_bp) if _n.endswith('.gpkg')) if os.path.isdir(_bp) else [_bp]
    for _bp in _bfiles:
        _bd = ogr.Open(_bp)
        for _f in _bd.GetLayer(): _bs[_f.GetField('ECO_ID')] = shapely.make_valid(shapely.from_wkb(bytes(_f.GetGeometryRef().ExportToWkb()))).buffer(0)
        del _bd
    _ds = ogr.Open(GPKG); _L = _ds.GetLayer(0); _L.SetAttributeFilter("REALM = 'Antarctica' AND ECO_ID <> 0"); _parts = []
    for _f in _L:
        _id = _f.GetField('ECO_ID')
        if _id in _bs: _parts.append(rot3031(_bs[_id])); continue
        _gg = shapely.make_valid(shapely.from_wkb(bytes(_f.GetGeometryRef().ExportToWkb()))).intersection(box(-180, -90, 180, -55))
        if not _gg.is_empty: _parts.append(shapely.make_valid(stransform(to3031, _gg)))
    del _ds
    _g0 = g
    if ECO in _bs: g = rot3031(_bs[ECO]).buffer(0)
    ECOS = unary_union(_parts + [g]).buffer(0)
    BSET = dict(file=os.environ['V3_BOUNDARY_SET'], files=len(_bfiles), ecos_in_set=sorted(_bs), km2_before=round(_g0.area / 1e6, 2), km2_after=round(g.area / 1e6, 2), removed_km2=round(_g0.difference(g).area / 1e6, 2), added_km2=round(g.difference(_g0).area / 1e6, 2)); del _g0, _parts
crs = QgsCoordinateReferenceSystem.fromProj(PROJ) if PROJ else QgsCoordinateReferenceSystem('EPSG:3031')

def polys(gg):
    """keep only polygon parts: intersections can return GeometryCollections, which a MultiPolygon memory layer silently drops"""
    ps = [q for q in shapely.get_parts(gg) if q.geom_type in ('Polygon', 'MultiPolygon') and not q.is_empty]
    return unary_union(ps) if ps else shapely.Polygon()
def mem(geoms, name, sym):
    ml = QgsVectorLayer('MultiPolygon?crs=EPSG:3031', name, 'memory'); fs = []
    if PROJ: ml.setCrs(crs)
    for gg in geoms:
        gg = polys(gg)
        if gg.is_empty: continue
        ft = QgsFeature(); ft.setGeometry(QgsGeometry.fromWkt(gg.wkt)); fs.append(ft)
    ml.dataProvider().addFeatures(fs); ml.updateExtents(); ml.setRenderer(QgsSingleSymbolRenderer(sym)); return ml
def simple(fill):
    return QgsFillSymbol.createSimple({'color': fill, 'style': 'solid', 'outline_style': 'no'})
def tiles(z):
    d = {}
    for nm, lyr, ext in R.TILE_LAYERS:
        zz = min(z, ICE_Z) if nm == 'Ice' else (min(z, 7) if nm == 'Admin' else z)   # v3: Admin (coastline only in Antarctica) capped at z7 -> ~2 GB less   # maps-for-free Ice tiles are blank poleward of ~80S above z5
        d[nm] = QgsRasterLayer(f'tilePixelRatio=1&type=xyz&url={R.MFF.format(lyr=lyr, ext=ext)}&zmax={zz}&zmin={zz}', nm, 'wms')
        assert d[nm].isValid(), nm
    # maps-for-free draws the Ross/Ronne ice shelves (as water) only at z7-8, with single missing tiles: stack both
    d['Water2'] = QgsRasterLayer(f'tilePixelRatio=1&type=xyz&url={R.MFF.format(lyr="water", ext="gif")}&zmax=8&zmin=8', 'Water8', 'wms')
    d['Water'] = QgsRasterLayer(f'tilePixelRatio=1&type=xyz&url={R.MFF.format(lyr="water", ext="gif")}&zmax=7&zmin=7', 'Water7', 'wms')
    return d
def render(layers, rect, w, h, transparent):
    ms = QgsMapSettings(); ms.setLayers(layers); ms.setDestinationCrs(crs); ms.setOutputSize(QSize(w, h)); ms.setOutputDpi(96)
    ms.setBackgroundColor(QColor(0, 0, 0, 0) if transparent else QColor(255, 255, 255)); ms.setExtent(rect)
    ms.setOutputImageFormat(QImage.Format_ARGB32_Premultiplied); ms.setFlag(QgsMapSettings.Antialiasing, True)
    ms.setTransformContext(QgsProject.instance().transformContext())
    if os.environ.get('V3_SEQ_RENDER'):   # opt-in (2026-10-17): layers one at a time -> lower peak memory for large exports (2x)
        from qgis.core import QgsMapRendererSequentialJob; j = QgsMapRendererSequentialJob(ms)
    else: j = QgsMapRendererParallelJob(ms)
    j.start(); j.waitForFinished()
    errs = [f'{e.layer}: {e.message}' for e in j.errors()]
    qi = j.renderedImage().convertToFormat(QImage.Format_RGBA8888); p = qi.constBits(); p.setsize(qi.sizeInBytes())
    return np.frombuffer(p, np.uint8).reshape(h, qi.bytesPerLine())[:, :w * 4].reshape(h, w, 4).copy(), errs
def down(a):
    return np.asarray(Image.fromarray(a, 'RGBA').convert('RGBa').resize((W, H), Image.LANCZOS).convert('RGBA'))
def over(dst, src):
    a = src[..., 3:4].astype(np.float32) / np.float32(255); dst[..., :3] = (src[..., :3] * a + dst[..., :3] * (1 - a)).round(); return dst
def no_cities(a):
    rgb = a[..., :3].astype(np.int16); al = a[..., 3]
    red = (al > 0) & (rgb[..., 0] >= 150) & (rgb[..., 1] <= 90) & (rgb[..., 2] <= 90) & (rgb[..., 0] - rgb[..., 1] >= 120)
    if not red.any(): return a, 0
    dark = (al > 0) & (rgb.max(2) <= 27); outl = ndi.binary_propagation(dark & ndi.binary_dilation(red, iterations=4), np.ones((3, 3), bool), dark)
    a[red | outl] = 0; return a, int(red.sum())

_SDS = ogr.Open(os.environ.get('NE_ICE_SHELVES', 'ne_10m_antarctic_ice_shelves_polys.shp'))
_LDS = ogr.Open(os.environ.get('NE_LAND', 'ne_10m_land.shp'))
LAND = unary_union([shapely.make_valid(stransform(to3031, shapely.make_valid(shapely.from_wkb(bytes(f.GetGeometryRef().ExportToWkb()))).intersection(box(-180, -90, 180, -55))))
                    for f in _LDS.GetLayer() if f.GetGeometryRef().GetEnvelope()[2] < -55]).buffer(0)
SHELVES = unary_union([shapely.make_valid(stransform(to3031, shapely.from_wkb(bytes(f.GetGeometryRef().ExportToWkb()))))
                        for f in _SDS.GetLayer()]).buffer(0)
def _land_glo30(land0):   # 2026-10-17 GLO-30 path (V3_GLO30_C3, glo30_c3.py; opt-in, default unchanged): the NE 10m land load above stops at 55S, so the
    # sub-Antarctic islands north of it (eco 133 Kerguelen/Crozet/Heard/Prince Edward; eco 129 South Georgia, Bouvet) were not land (-> 'shelf'/sea by the
    # Terrarium test). Add every NE 10m land polygon reaching south of V3_GLO30_LAND_NORTH (default 40S), clipped there. Same source (NE 10m land).
    lat_n = float(os.environ.get('V3_GLO30_LAND_NORTH', '-40'))
    _d = ogr.Open(os.environ.get('NE_LAND', 'ne_10m_land.shp'))
    _p = [shapely.make_valid(stransform(to3031, shapely.make_valid(shapely.from_wkb(bytes(f.GetGeometryRef().ExportToWkb()))).intersection(box(-180, -90, 180, lat_n))))
          for f in _d.GetLayer() if f.GetGeometryRef().GetEnvelope()[2] < lat_n]
    del _d; return unary_union([land0] + [q for q in _p if not q.is_empty]).buffer(0)
if os.environ.get('V3_GLO30_C3', '0') not in ('', '0', 'off'): LAND = _land_glo30(LAND)
DEMGRID_INFO = {}
def demgrid(rect, w, h, z):
    """AWS Terrarium DEM (public) -> elevation on the EPSG:3031 render grid (via a Web-Mercator mosaic + GDAL warp)."""
    import urllib.request, io
    from osgeo import gdal; gdal.UseExceptions()
    tr = pyproj.Transformer.from_crs(PROJ or 3031, 4326, always_xy=True).transform
    xs = np.linspace(rect.xMinimum(), rect.xMaximum(), 60); ys = np.linspace(rect.yMinimum(), rect.yMaximum(), 60)
    X, Y = np.meshgrid(xs, ys); lo, la = tr(X, Y); la = np.clip(la, -85.0, 85.0)
    zd = max(3, min(z, 6)); n = 2 ** zd
    tx = ((lo + 180) / 360 * n).astype(int) % n; ty = ((1 - np.arcsinh(np.tan(np.radians(la))) / np.pi) / 2 * n).astype(int).clip(0, n - 1)
    ty0, ty1 = ty.min(), ty.max(); txs = sorted(set(tx.ravel().tolist()))
    O = 20037508.342789244; T = 2 * O / n
    # handle wrap: map tile columns to a contiguous run
    cols = txs if max(txs) - min(txs) < n / 2 else sorted([t if t >= n / 2 else t + n for t in txs])
    c0, c1 = cols[0], cols[-1]
    M = np.full(((ty1 - ty0 + 1) * 256, (c1 - c0 + 1) * 256), np.nan, np.float32)
    def get(x, y):
        u = f'https://s3.amazonaws.com/elevation-tiles-prod/terrarium/{zd}/{x % n}/{y}.png'
        for _ in range(3):
            try:
                a = np.asarray(Image.open(io.BytesIO(urllib.request.urlopen(u, timeout=30).read())).convert('RGB')).astype(np.float32)
                return a[..., 0] * 256 + a[..., 1] + a[..., 2] / 256 - 32768
            except Exception as e: err = e
        return None   # missing tile -> stays NaN, filled below (never 0 m: that made flat pale rectangles)
    from concurrent.futures import ThreadPoolExecutor
    jobs = [(x, y) for x in range(c0, c1 + 1) for y in range(ty0, ty1 + 1)]
    with ThreadPoolExecutor(8) as ex:
        for (x, y), e in zip(jobs, ex.map(lambda t: get(*t), jobs)):
            if e is not None: M[(y - ty0) * 256:(y - ty0 + 1) * 256, (x - c0) * 256:(x - c0 + 1) * 256] = e
    # sample the mosaic directly per output cell (handles the 180-deg wrap, which a GDAL warp of a shifted mosaic does not)
    q = 4; hq, wq = (h + q - 1) // q, (w + q - 1) // q
    xs = rect.xMinimum() + (np.arange(wq, dtype=np.float64) + 0.5) * (rect.width() / wq)
    ys = rect.yMaximum() - (np.arange(hq, dtype=np.float64) + 0.5) * (rect.height() / hq)
    X, Y = np.meshgrid(xs, ys); lo, la = tr(X, Y); la = np.clip(la, -85.0, 85.0); del X, Y
    gx = (lo + 180) / 360 * n * 256 - c0 * 256; gx = np.where(gx < 0, gx + n * 256, gx)
    gy = (1 - np.arcsinh(np.tan(np.radians(la))) / np.pi) / 2 * n * 256 - ty0 * 256
    # 2026-10-18 sea-streak fix (shared shardlib.terrarium_presmooth): only when the DEM is magnified (ground DEM cell > ground q-cell), so frames
    # where the q grid already averages several DEM px (Adelie polar pair) keep their exact output
    _latc = float(np.nanmean(la)); _rw = rect.width(); _wq = wq
    import stripctx; _SF = stripctx.full()
    if _SF is not None:   # strip mode: frame-centre latitude + DEM magnification of the WHOLE map (exact geometry, same grid resolution)
        _wq = (int(round(_SF[4] * OS)) + 3) // 4; _hq = (int(round(_SF[5] * OS)) + 3) // 4; _rw = _SF[2] - _SF[0]
        _xs = _SF[0] + (np.arange(_wq) + 0.5) * (_rw / _wq); _ys = _SF[3] - (np.arange(_hq) + 0.5) * ((_SF[3] - _SF[1]) / _hq)
        _X, _Y = np.meshgrid(_xs, _ys); _la = np.clip(tr(_X, _Y)[1], -85.0, 85.0); _latc = float(np.nanmean(_la)); del _X, _Y, _la
    _kps = (1 + math.sin(math.radians(71))) / (1 + math.sin(math.radians(abs(_latc))))
    DEMGRID_INFO.update(dem_cell_over_grid=round((T / 256 * math.cos(math.radians(_latc))) / (_rw / _wq / _kps), 3), lat_c=round(_latc, 2), presmooth=False)
    if DEMGRID_INFO['dem_cell_over_grid'] > 1.0:
        import shardlib as _shl; _pk = _shl.sea_relief(DEMGRID_INFO['dem_cell_over_grid'])[1]; M = _shl.terrarium_presmooth(M, zd, _latc, k=_pk); DEMGRID_INFO['presmooth'] = True; DEMGRID_INFO['presmooth_k'] = round(_pk, 3)
    Eq = ndi.map_coordinates(M, [gy.ravel() - 0.5, gx.ravel() - 0.5], order=1, mode='nearest').reshape(hq, wq).astype(np.float32)
    del M, gx, gy, lo, la
    Eq = ndi.gaussian_filter(Eq, 1.2)   # soften the coarse polar DEM (stair-step terraces)
    E = ndi.zoom(Eq, (h / hq, w / wq), order=1)[:h, :w]
    if E.shape != (h, w): E = np.pad(E, ((0, h - E.shape[0]), (0, w - E.shape[1])), mode='edge')
    return E.astype(np.float32)
def hillshade(dem, px, az=315, alt=40, zf=2.0):
    gy, gx = np.gradient(dem * zf, px)
    slope = np.arctan(np.hypot(gx, gy)); aspect = np.arctan2(-gx, gy)
    a, b = np.radians(360 - az + 90), np.radians(alt)
    hs = np.sin(b) * np.cos(slope) + np.cos(b) * np.sin(slope) * np.cos(a - aspect)
    return np.clip(hs, 0, 1) / max(np.sin(b), 1e-6) - 1.0   # 0 on flat ice, +/- on slopes
_STAGE = ['start']; _T0 = time.time() if 'time' in globals() else None
def _memv():   # 05:4x executor: (rss MB, peak rss MB, MemAvailable MB, balloon MB)
    st_ = open('/proc/self/status').read(); g = lambda k: int(st_.split(k + ':')[1].split()[0]) // 1024
    av = int(open('/proc/meminfo').read().split('MemAvailable:')[1].split()[0]) // 1024
    try: vs = dict(l.split() for l in open('/proc/vmstat')); bl = (int(vs.get('balloon_inflate', 0)) - int(vs.get('balloon_deflate', 0))) * 4 // 1024
    except Exception: bl = -1
    return g('VmRSS'), g('VmHWM'), av, bl
def _rss(tag):
    _STAGE[0] = tag; r, h, av, bl = _memv()
    print('RSS', tag, r, 'MB', f'| hwm {h} avail {av} balloon {bl} t {int(time.time() - _T0) if _T0 else -1}s', flush=True)
if os.environ.get('V3_MEMLOG', '1') != '0':   # 05:4x executor: background sampler every 15 s (stage at an OOM-guard kill is visible in the log)
    import threading as _thr, time as _tm
    def _sampler():
        while True:
            _tm.sleep(15)
            try: r, h, av, bl = _memv(); print('MEM', _STAGE[0], f'rss {r} hwm {h} avail {av} balloon {bl}', flush=True)
            except Exception: pass
    _thr.Thread(target=_sampler, daemon=True).start()
def variant(kind, margin):
    t0 = time.time(); warns = []
    x0, y0, x1, y1 = g.bounds; cx, cy = (x0 + x1) / 2, (y0 + y1) / 2
    res = max((x1 - x0) * margin / W, (y1 - y0) * margin / H)
    ov = os.environ.get('V3_EXTENT_' + kind.upper())   # 'x0,y0,x1,y1' in EPSG:3031: explicit frame (aspect kept, centred)
    if ov:
        e = [float(v) for v in ov.split(',')]; cx, cy = (e[0] + e[2]) / 2, (e[1] + e[3]) / 2
        res = max((e[2] - e[0]) / W, (e[3] - e[1]) / H); margin = f'explicit {ov}'
    rect = QgsRectangle(cx - res * W / 2, cy - res * H / 2, cx + res * W / 2, cy + res * H / 2)
    # tile zoom: tile ground resolution at 70S must be <= the oversampled render resolution
    z = min(11, math.ceil(math.log2(R.RES0 * math.cos(math.radians(70)) / (res / OS))) + int(os.environ.get('V3_TILE_Z_PLUS', '0')))   # strip mode: the half-size whole-map pass keeps the full map's tile zoom
    T = tiles(z); fr = box(rect.xMinimum(), rect.yMinimum(), rect.xMaximum(), rect.yMaximum())
    PX = Qgis.RenderUnit.Pixels
    # dots decision on the final-resolution raster
    _rss('pre_fill')
    fill, _ = render([mem([g], 't', simple('0,0,0,255'))], rect, W, H, True)
    fm = fill[..., 3] > 127; interior = ndi.binary_erosion(fm, iterations=int(math.ceil(LW)))
    lab, n = ndi.label(fm); dots = False   # v3: no dots, fill whisper-light/none
    st = dict(R.STYLE, line_color=LINE_RGB + (255,), line_width_px=LW, dot_fill=(0, 0, 0, 0), dot_stroke=(0, 0, 0, 0),
              casing=CASE_RGB, casing_px=CAS)
    sym = R.build_symbol(QgsFillSymbol, QgsSimpleMarkerSymbolLayer, QgsMarkerSymbol, QgsPointPatternFillSymbolLayer,
                         QgsSimpleLineSymbolLayer, Qgis, QColor, Qt, st=st)
    # split: layer0 = dots, layers 1..2 = casing + line
    dsym = sym.clone(); [dsym.deleteSymbolLayer(1) for _ in range(dsym.symbolLayerCount() - 1)]
    lsym = sym.clone(); lsym.deleteSymbolLayer(0)
    if not dots: dsym = simple('0,0,0,0')
    # scale pixel sizes for the oversampled render
    for s in (dsym, lsym):
        for i in range(s.symbolLayerCount()):
            sl = s.symbolLayer(i)
            if isinstance(sl, QgsSimpleLineSymbolLayer): sl.setWidth(sl.width() * OS)
            if isinstance(sl, QgsPointPatternFillSymbolLayer):
                sl.setDistanceX(sl.distanceX() * OS); sl.setDistanceY(sl.distanceY() * OS); sl.setDisplacementX(sl.displacementX() * OS)
                sl.subSymbol().setSize(sl.subSymbol().size() * OS)
    _rss('pre_vectors')
    _fb = fr.buffer(res * 50); _ri_s, _ec_s = ri, ECOS
    # 11:xx executor (user-approved, 127 polar Zoom OOM): the clip + buffer + difference below took ~8 GB for 127 frames (fitted boundary_b_127:
    # 2.5 M vertices; buffer of the ecoregion union at ~1 px). Opt-in V3_VEC_SIMPLIFY=1 (default OFF -> byte-identical to before): above
    # V3_VEC_SIMPLIFY_MINV vertices (default 1 M) the Rock and Ice + ecoregion union are clipped to the frame bbox and simplified at res/OS/4
    # (0.25 render px, invisible; the same idea as the 06:0x SCAR coast fix). Only the white Rock-and-Ice fill and the ecoregion relief mask use
    # these; the outline (gl / visrock) is untouched.
    if os.environ.get('V3_VEC_SIMPLIFY', '0') not in ('', '0', 'off'):
        _bx = _fb.bounds; _ri_c = shapely.clip_by_rect(ri, *_bx); _ec_c = shapely.clip_by_rect(ECOS, *_bx); _tol = res / OS / 4.0
        _nv = int(shapely.get_num_coordinates(_ri_c)) + int(shapely.get_num_coordinates(_ec_c))
        if _nv > int(os.environ.get('V3_VEC_SIMPLIFY_MINV', '1000000')):
            _ri_s = shapely.make_valid(shapely.simplify(_ri_c, _tol)); _ec_s = shapely.make_valid(shapely.simplify(_ec_c, _tol))
            print('VEC_SIMPLIFY applied: tol', round(_tol, 1), 'm, vertices', _nv, '->', int(shapely.get_num_coordinates(_ri_s)) + int(shapely.get_num_coordinates(_ec_s)), flush=True)
        else: print('VEC_SIMPLIFY not applied: vertices', _nv, '<= V3_VEC_SIMPLIFY_MINV', flush=True)
        del _ri_c, _ec_c
    gl = [g.intersection(_fb)]
    eco_f = _ec_s.intersection(_fb)
    ri_d = _ri_s.intersection(_fb).difference(eco_f.buffer(res / OS * 1.5))   # Rock and Ice never over an ecoregion (+1.5 px AA margin)
    _rss('pre_base_tiles')
    base, e1 = render([T['Water'], T['Water2'], mem([ri_d], 'ri', simple('255,255,255,255')),
                       mem([cap], 'cap', simple('255,255,255,255')), T['Ice'], T['Relief']], rect, WO, HO, False)
    base = base.astype(np.float32)
    # inside the Antarctic ecoregions (outside the tile-less polar cap): relief + water only, no Ice tiles / Rock and Ice fill on top
    _rss('pre_eco_tiles')
    eb, _ = render([T['Water'], T['Water2'], T['Relief']], rect, WO, HO, False)
    em_, _ = render([mem([eco_f.difference(cap)], 'eco', simple('0,0,0,255'))], rect, WO, HO, True)
    ecom = ndi.binary_dilation(em_[..., 3] > 0, iterations=1); del em_
    base[ecom, :3] = eb[ecom, :3]; LAYER = dict(rule='rock/ice under every Antarctic ecoregion (2026-10-17)', eco_px_relief_oversampled=int(ecom.sum())); del eb
    _rss('base')
    hh, ww = base.shape[:2]
    # ice shelves: Natural Earth 10m polygons filled in one ice colour -> no tile seams / no-data column on the Ross Ice Shelf
    shm, _ = render([mem([SHELVES.intersection(fr.buffer(res * 50))], 'shelf', simple('0,0,0,255'))], rect, ww, hh, True)
    shelf = ndi.binary_closing(shm[..., 3] > 0, iterations=2)   # NE shelves are split into pieces: close the anti-aliased shared edges (seams)
    del shm
    base[shelf, :3] = SHELF_RGB
    # ice = Rock and Ice / Ice-tile white / polar cap / shelves -> hillshade instead of flat white
    dem = demgrid(rect, ww, hh, z)
    hs = hillshade(np.maximum(dem, 0), res / OS)
    _rss('dem')
    # sea: everything that is neither NE land nor NE ice shelf -> depth-ramped seafloor from Terrarium bathymetry (no tile seams)
    lm, _ = render([mem([LAND.intersection(fr.buffer(res * 50))], 'land', simple('0,0,0,255'))], rect, ww, hh, True)
    offland = (lm[..., 3] <= 127)
    shelf |= offland & (dem > 2.0)          # ice shelf / grounded ice not in the NE shelf polygons -> ice, not pale flat 'sea'
    sea = offland & ~shelf
    del lm, offland
    SEAP = None; _spm = None; _ipm_sea = None
    if os.environ.get('V3_SEA_PATCH'):   # opt-in (2026-10-17 tile coastline fix): vetted polygons off the true (SCAR ADD) coastline drawn as sea in the sampled surrounding sea tone
        _sp = rot3031(_gpkg_union(os.environ['V3_SEA_PATCH']))
        _spm, _ = render([mem([_sp.intersection(fr.buffer(res * 50))], 'seap', simple('0,0,0,255'))], rect, ww, hh, True); _spm = _spm[..., 3] > 127
        sea_orig_ = sea.copy(); sea |= _spm; shelf &= ~_spm; SEAP = dict(file=os.environ['V3_SEA_PATCH'], px_oversampled=int(_spm.sum()), spots=[])
    if os.environ.get('V3_ICE_PATCH') and os.environ.get('V3_ICE_PATCH_INCLUDE_SEA'):   # opt-in: ice patch also where NE 10m calls it sea (patch polygons already clipped to the SCAR ADD coastline)
        _ip0 = rot3031(_gpkg_union(os.environ['V3_ICE_PATCH']))
        _ipm_sea, _ = render([mem([_ip0.intersection(fr.buffer(res * 50))], 'icep0', simple('0,0,0,255'))], rect, ww, hh, True); _ipm_sea = (_ipm_sea[..., 3] > 127) & sea
        if _spm is not None: _ipm_sea &= ~_spm
        sea &= ~_ipm_sea
    dep = np.clip(-dem / 3000.0, 0, 1)[..., None]
    seacol = np.array([196., 220., 246.]) * (1 - dep) + np.array([92., 132., 206.]) * dep
    import shardlib as _shl; _sstr = _shl.sea_relief(DEMGRID_INFO.get('dem_cell_over_grid'))[0]; DEMGRID_INFO['sea_hillshade_strength'] = round(_sstr, 4)   # 2026-10-18 sea-streak fix #2
    hss = np.clip(1.0 + _sstr * hillshade(dem, res / OS, zf=6.0), 0.85, 1.06)[..., None]
    dep = dep.astype(np.float32); seacol = (np.array([196., 220., 246.], np.float32) * (1 - dep) + np.array([92., 132., 206.], np.float32) * dep)
    base[sea, :3] = np.clip(seacol * hss, 0, 255)[sea]
    del dep, seacol, hss
    if SEAP is not None:   # sampled sea tone: median of the surrounding (unpatched) sea ring, soft edge
        _lab, _n = ndi.label(_spm)
        for _i, _sl in enumerate(ndi.find_objects(_lab)):
            _pad = int(60 * OS); y0_, y1_ = max(0, _sl[0].start - _pad), min(hh, _sl[0].stop + _pad); x0_, x1_ = max(0, _sl[1].start - _pad), min(ww, _sl[1].stop + _pad)
            pm_ = _lab[y0_:y1_, x0_:x1_] == _i + 1
            if pm_.sum() < 2: continue
            dd_ = ndi.distance_transform_edt(~pm_); bw_ = base[y0_:y1_, x0_:x1_, :3]
            ring_ = (dd_ > 2 * OS) & (dd_ <= 25 * OS) & sea_orig_[y0_:y1_, x0_:x1_] & ~_spm[y0_:y1_, x0_:x1_]
            if ring_.sum() < 20: continue
            tone_ = np.median(bw_[ring_], axis=0)
            al_ = np.clip(ndi.gaussian_filter(ndi.binary_dilation(pm_, iterations=max(1, int(OS))).astype(np.float32), sigma=1.2 * OS), 0, 1)
            al_[pm_] = 1.0; al_[~(sea[y0_:y1_, x0_:x1_] | pm_)] = 0.0; al_ = al_[..., None]
            base[y0_:y1_, x0_:x1_, :3] = bw_ * (1 - al_) + tone_ * al_
            SEAP['spots'].append(dict(px_oversampled=int(pm_.sum()), tone_rgb=[int(v) for v in tone_], ring_px=int(ring_.sum())))
        del _lab, sea_orig_
    _rss('sea')
    rgbf = base[..., :3]
    ice = (shelf | (~sea & (rgbf.min(2) >= 225) & (rgbf.max(2) - rgbf.min(2) <= 20))) & ~ecom   # no ice recolour inside ecoregions
    ICEP = None
    if os.environ.get('V3_ICE_PATCH'):   # opt-in (2026-10-17): vetted polygons where the relief tiles show bare lowland but SCAR ADD maps no rock -> drawn as ice
        _ip = rot3031(_gpkg_union(os.environ['V3_ICE_PATCH']))
        _ipm, _ = render([mem([_ip.intersection(fr.buffer(res * 50))], 'icep', simple('0,0,0,255'))], rect, ww, hh, True)
        _ipm = (_ipm[..., 3] > 127) & ~sea & ~ecom
        if _ipm_sea is not None: _ipm |= _ipm_sea & ~ecom
        ICEP = dict(file=os.environ['V3_ICE_PATCH'], px_oversampled=int(_ipm.sum()), mode=os.environ.get('V3_ICE_PATCH_MODE', 'land-ice'))
        if ICEP['mode'] == 'land-ice': ice |= _ipm; del _ipm
    hsh = hillshade(dem, res / OS, zf=6.0)   # shelf: gentle surface -> strong exaggeration so it reads as shaded ice
    shade = np.clip(np.where(shelf, 1.0 + 0.30 * hsh, 1.0 + 0.35 * hs), 0.62, 1.04)[..., None]; del hsh
    col = np.where(shelf[..., None], SHELF_RGB, ICE_RGB)
    base[..., :3] = np.where(ice[..., None], np.clip(col * shade, 0, 255), base[..., :3])
    if ICEP and ICEP['mode'] == 'sampled':   # 2026-10-17: patch drawn in the tone + shading spread of the adjacent ice (shelf), soft edge
        _lab, _n = ndi.label(_ipm); ICEP['spots'] = []
        for _i, _sl in enumerate(ndi.find_objects(_lab)):
            _pad = int(60 * OS); y0_, y1_ = max(0, _sl[0].start - _pad), min(hh, _sl[0].stop + _pad); x0_, x1_ = max(0, _sl[1].start - _pad), min(ww, _sl[1].stop + _pad)
            pm_ = _lab[y0_:y1_, x0_:x1_] == _i + 1
            if pm_.sum() < (1 if os.environ.get('V3_ICE_PATCH_SELF_FALLBACK') else 4 * OS * OS): continue
            dd_ = ndi.distance_transform_edt(~pm_)
            bw_ = base[y0_:y1_, x0_:x1_, :3]
            ice_like = (bw_.min(2) >= 200) & ((bw_[..., 2] - bw_[..., 0]) <= 40)   # ice / shelf tones only (no sea, no relief colours)
            ring_ = (dd_ > 3 * OS) & (dd_ <= 40 * OS) & ice_like & ~sea[y0_:y1_, x0_:x1_] & ~ecom[y0_:y1_, x0_:x1_] & ~_ipm[y0_:y1_, x0_:x1_]
            _rs = ring_ & shelf[y0_:y1_, x0_:x1_]; src_ = 'adjacent ice shelf'
            if _rs.sum() >= 50: ring_ = _rs
            else: src_ = 'adjacent land ice'
            if ring_.sum() < 50 and os.environ.get('V3_ICE_PATCH_SELF_FALLBACK'):   # opt-in: no ice around (offshore island) -> sample the island's own existing ice inside the patch
                ring_ = pm_ & ice_like & ~ecom[y0_:y1_, x0_:x1_]; src_ = "island's own existing ice (inside the patch)"
            if ring_.sum() < 50 and os.environ.get('V3_ICE_PATCH_SELF_FALLBACK'):   # tiny islet with no ice of its own -> renderer land-ice colour (= the sampled tone of the larger islands)
                tone_ = ICE_RGB.copy(); tsd_ = 0.01; src_ = 'renderer land-ice colour (no ice to sample)'
            elif ring_.sum() < 50: continue
            else: tone_ = np.median(bw_[ring_], axis=0); lum_ = bw_[ring_].mean(1); tsd_ = float(np.std(lum_) / max(np.mean(lum_), 1))
            hs_ = shade[y0_:y1_, x0_:x1_, 0]; hp_ = hs_[pm_]; z_ = (hs_ - hp_.mean()) / max(hp_.std(), 1e-6)
            sh_ = np.clip(1.0 + z_ * tsd_, 0.85, 1.06)[..., None]
            new_ = np.clip(tone_ * sh_, 0, 255)
            al_ = np.clip(ndi.gaussian_filter(ndi.binary_dilation(pm_, iterations=max(1, int(OS))).astype(np.float32), sigma=1.2 * OS), 0, 1)
            al_[pm_] = 1.0; al_[ecom[y0_:y1_, x0_:x1_]] = 0.0; al_ = al_[..., None]
            base[y0_:y1_, x0_:x1_, :3] = bw_ * (1 - al_) + new_ * al_
            ICEP['spots'].append(dict(px_oversampled=int(pm_.sum()), tone_rgb=[int(v) for v in tone_], shade_rel_sd=round(tsd_, 4), ring_px=int(ring_.sum()), sampled_from=src_))
        del _ipm, _lab
    SCARC = None; _rk_a = None; _s60 = None; SCAR_LINE = None
    _scp = os.environ.get('V3_SCAR_COAST', SCAR_COAST_DEFAULT if os.environ.get('V3_ANTARCTIC_FIX') else '0')
    if _scp not in ('', '0', 'off'):   # 2026-10-17 'one coastline' ruling (see SCAR_COAST_DEFAULT)
        _frb = fr.buffer(res * 50); _fr31 = _aff.rotate(_frb, -ROT, origin=(0, 0)) if ROT else _frb
        _cg, _fl = scar_coast(_scp, _fr31, res * float(os.environ.get('V3_SCAR_CLOSE_PX', '0.75'))); _rkp = os.environ.get('V3_SCAR_ROCK', SCAR_ROCK_DEFAULT); _rk = scar_rock(_rkp, _fr31)
        def _msk(geom, nm):
            if geom.is_empty: return np.zeros((hh, ww), np.uint8)
            a_, _ = render([mem([geom.intersection(_frb)], nm, simple('0,0,0,255'))], rect, ww, hh, True); return a_[..., 3]
        _mina = float(os.environ.get('V3_SCAR_MIN_PX2', '0')) * res * res
        if _mina > 0: _cg = unary_union([q for q in shapely.get_parts(_cg) if q.area >= _mina]).buffer(0); _fl = _fl.intersection(_cg)
        SCAR_LINE = rot3031(_cg); m_all = _msk(SCAR_LINE, 'scar_all') > 127; m_fl = _msk(rot3031(_fl), 'scar_float') > 127
        _rk_a = _msk(rot3031(_rk), 'scar_rock').astype(np.float32) / 255
        _s60 = _msk(Polygon([to3031(lon, -60.0) for lon in np.linspace(-180, 180, 721)]), 's60') > 127
        _inside = bool(os.environ.get('V3_SCAR_INSIDE_ECO'))
        out_ = _s60 & (np.ones_like(ecom) if _inside else ~ecom); seaS = out_ & ~m_all; iceS = out_ & m_all; _ns = seaS & ~sea
        # efficiency/band rule (ACB 2026-10-17): agreeing ice is only re-shaded inside a band of V3_SCAR_BAND_KM (5 km) around the SCAR coast and
        # rock; pixels where tiles and SCAR disagree (tile ice beyond the SCAR front, tile sea/land/rock colour on SCAR ice) are always repainted
        _bkm = float(os.environ.get('V3_SCAR_BAND_KM', '0'))
        if _bkm > 0:
            _edge = (m_all ^ ndi.binary_erosion(m_all)) | (_rk_a > 0.0)
            _band = ndi.distance_transform_edt(~_edge) <= _bkm * 1000.0 / (res / OS)
            _rgbb = base[..., :3]; _icelike = (_rgbb.min(2) >= 200) & ((_rgbb[..., 2] - _rgbb[..., 0]) <= 40) & ~sea
            iceS = iceS & (_band | ~_icelike); del _edge, _rgbb, _icelike
        if os.environ.get('V3_DIAG_NPZ'):
            np.savez_compressed(os.environ['V3_DIAG_NPZ'], ecom=ecom, sea_prev=sea, shelf_prev=shelf, ice_prev=ice, m_all=m_all, m_fl=m_fl, rk_a=(_rk_a * 255).astype(np.uint8), s60=_s60, base_prev=base.astype(np.uint8))
        # sea beyond the SCAR ice front: same depth ramp, seafloor-only hillshade (Terrarium heights of vanished tongues/shelves ignored)
        _d0 = np.minimum(dem, 0); _dep = np.clip(-_d0 / 3000.0, 0, 1).astype(np.float32)[..., None]
        _sc = np.array([196., 220., 246.], np.float32) * (1 - _dep) + np.array([92., 132., 206.], np.float32) * _dep
        _hs0 = np.clip(1.0 + 0.18 * hillshade(_d0, res / OS, zf=6.0), 0.85, 1.06)[..., None]
        base[_ns, :3] = np.clip(_sc * _hs0, 0, 255)[_ns]; del _d0, _dep, _sc, _hs0
        # ice inside the SCAR coast: grounded = land-ice colour, SCAR ice shelf / tongue = shelf colour (cooler white), renderer shading
        _hsh = hillshade(dem, res / OS, zf=6.0)
        _sh = np.clip(np.where(m_fl, 1.0 + 0.30 * _hsh, 1.0 + 0.35 * hs), 0.62, 1.04)[..., None]; del _hsh
        base[iceS, :3] = np.clip(np.where(m_fl[..., None], SHELF_RGB, ICE_RGB) * _sh, 0, 255)[iceS]; del _sh
        SCARC = dict(coast=_scp, rock=_rkp, close_px=float(os.environ.get('V3_SCAR_CLOSE_PX', '0.75')), rule="south of 60S outside the ecoregions: inside SCAR ADD v7.11 coastline (land+rumple+ice shelf+ice tongue) = ice (shelf/tongue in the shelf colour), outside = sea; Admin-tile coastline replaced by the SCAR line (grey 128, alpha 178)",
                     new_sea_px_oversampled=int(_ns.sum()), new_ice_px_oversampled=int((iceS & (sea | ~ice)).sum()), float_px_oversampled=int((iceS & m_fl).sum()),
                     km2_in_frame=dict(coast=round(_cg.area / 1e6, 1), floating=round(_fl.area / 1e6, 1), rock=round(_rk.area / 1e6, 2)))
        sea = (sea & ~out_) | seaS; shelf = (shelf & ~out_) | (iceS & m_fl); ice = (ice & ~out_) | (out_ & m_all)
        SCARC.update(inside_ecoregions=_inside, band_km=_bkm or None)
        del m_all, m_fl, out_, seaS, iceS, _ns, _cg, _fl, _rk
    if os.environ.get('V3_SEA_MASK_OUT'):   # opt-in QA (2026-10-17): renderer sea mask at output px (uint8 = sea fraction x 255, box filter); V3_SEA_MASK_ONLY=1 stops here (no map)
        Image.fromarray(np.asarray(Image.fromarray(sea.astype(np.float32)).resize((W, H), Image.BOX)).__mul__(255).round().clip(0, 255).astype(np.uint8)).save(os.environ['V3_SEA_MASK_OUT'])
        if os.environ.get('V3_SEA_MASK_ONLY'): print('SEA_MASK_ONLY saved', os.environ['V3_SEA_MASK_OUT'], flush=True); sys.exit(0)
    ISLR = None
    if os.environ.get('V3_ISLAND_RELIEF'):   # opt-in (2026-10-17, Balleny): per-island tile relief shifted onto the SCAR footprint, recoloured to the shaded-ice palette
        _lum = lambda a: a[..., 0] * 0.299 + a[..., 1] * 0.587 + a[..., 2] * 0.114
        _li = float(_lum(ICE_RGB[None, :])[0])
        _cr = (_lum(base[..., :3]) / _li)[ice & ~shelf & ~ecom]   # continent land ice: shading factor = luminance / ice colour luminance
        _cs_ = _cr[np.abs(_cr - 1.0) > 0.03]   # sloped (shaded) ice only -> spread
        import stripctx; _cm, _cs = stripctx.val('island_relief_ice_shade', lambda: [float(np.median(_cr)), float(np.std(_cs_))] if _cs_.size > 100 else [1.0, 0.075])
        _rel, _ = render([T['Relief']], rect, ww, hh, True); _rel = _rel[..., :3].astype(np.float32)
        _rl = _rel[..., 2] <= np.maximum(_rel[..., 0], _rel[..., 1]) + 10   # tile land (blue not dominant)
        ISLR = dict(file=os.environ['V3_ISLAND_RELIEF'], continent_slope_shade_median=round(_cm, 4), continent_slope_shade_sd=round(_cs, 4), islands=[])
        _ds_ = ogr.Open(os.environ['V3_ISLAND_RELIEF'])
        for f_ in _ds_.GetLayer():
            nm_, mode_ = f_.GetField('NAME'), f_.GetField('MODE'); dxm_, dym_ = float(f_.GetField('DX_M') or 0), float(f_.GetField('DY_M') or 0)
            gi_ = rot3031(shapely.make_valid(shapely.from_wkb(bytes(f_.GetGeometryRef().ExportToWkb())))).intersection(fr.buffer(res * 50)); dxm_, dym_ = rotvec(dxm_, dym_)   # DX/DY stored in EPSG:3031
            if gi_.is_empty: continue
            if mode_ == 'rema':   # opt-in per island (2026-10-17, Balleny Young/Borradaile): soft hillshade from REMA v2 500 m (V3_REMA_DEM), same land-ice shading as the continent
                mk_, _ = render([mem([gi_], 'isl', simple('0,0,0,255'))], rect, ww, hh, True); a_ = mk_[..., 3].astype(np.float32) / 255; del mk_
                if not (a_ > 0).any(): continue
                ys_, xs_ = np.nonzero(a_ > 0); _p = 12; y0_, y1_, x0_, x1_ = max(0, ys_.min() - _p), min(hh, ys_.max() + _p), max(0, xs_.min() - _p), min(ww, xs_.max() + _p)
                from osgeo import gdal; gdal.UseExceptions(); _px = res / OS
                _wx0 = rect.xMinimum() + x0_ * _px; _wy1 = rect.yMaximum() - y0_ * _px
                _wd = gdal.Warp('', os.environ.get('V3_REMA_DEM', 'rema_mosaic_500m_v2.0_filled_cop30_dem.tif'), format='MEM', dstSRS=(PROJ or 'EPSG:3031'),
                                outputBounds=(_wx0, _wy1 - (y1_ - y0_) * _px, _wx0 + (x1_ - x0_) * _px, _wy1), width=x1_ - x0_, height=y1_ - y0_, resampleAlg='cubicspline', srcNodata=-9999, dstNodata=np.nan)
                dm_ = _wd.GetRasterBand(1).ReadAsArray().astype(np.float32); del _wd
                dm_ = np.where(np.isfinite(dm_), np.maximum(dm_, 0), 0); dm_ = ndi.gaussian_filter(dm_, 0.8 * OS)   # soft
                fac_ = np.clip(1.0 + 0.35 * hillshade(dm_, _px), 0.62, 1.04)   # = the continent's land-ice shading (Terrarium hillshade zf 2 x 0.35)
                fin_ = a_[y0_:y1_, x0_:x1_] > 0.5; fsd_ = float(fac_[fin_].std()) if fin_.any() else 0.0; zmax_ = float(dm_[fin_].max()) if fin_.any() else 0.0
                if fsd_ < float(os.environ.get('V3_REMA_MIN_SD', '0.01')):   # REMA too coarse to show at map scale -> keep the flat ice patch
                    ISLR['islands'].append(dict(name=nm_, mode='rema -> flat (too coarse at map scale)', shade_sd=round(fsd_, 4), dem_max_m=round(zmax_), footprint_px=int(fin_.sum()))); continue
                new_ = np.clip(ICE_RGB * fac_[..., None], 0, 255); al_ = a_[y0_:y1_, x0_:x1_][..., None]
                bw_ = base[y0_:y1_, x0_:x1_, :3]; base[y0_:y1_, x0_:x1_, :3] = bw_ * (1 - al_) + new_ * al_
                ISLR['islands'].append(dict(name=nm_, mode='rema', dem='REMA v2 500 m filled_cop30 (Howat et al. 2022, doi:10.7910/DVN/EBW8UC, CC BY 4.0)', shade_sd=round(fsd_, 4), dem_max_m=round(zmax_), footprint_px=int(fin_.sum()))); continue
            if mode_ != 'shift': ISLR['islands'].append(dict(name=nm_, mode=mode_)); continue
            mk_, _ = render([mem([gi_], 'isl', simple('0,0,0,255'))], rect, ww, hh, True); a_ = mk_[..., 3].astype(np.float32) / 255; del mk_
            ys_, xs_ = np.nonzero(a_ > 0); y0_, y1_, x0_, x1_ = max(0, ys_.min() - 4), min(hh, ys_.max() + 5), max(0, xs_.min() - 4), min(ww, xs_.max() + 5)
            sx_, sy_ = int(round(dxm_ / (res / OS))), int(round(-dym_ / (res / OS)))   # tile = SCAR shifted by (sx_, sy_) px -> sample the tile at (y+sy_, x+sx_)
            yy_, xx_ = np.mgrid[y0_:y1_, x0_:x1_]; yy_ = np.clip(yy_ + sy_, 0, hh - 1); xx_ = np.clip(xx_ + sx_, 0, ww - 1)
            rs_ = _rel[yy_, xx_]; lm_ = ndi.gaussian_filter(_rl[yy_, xx_].astype(np.float32), 0.7)
            L_ = _lum(rs_); w_ = (a_[y0_:y1_, x0_:x1_] > 0.5) & (lm_ > 0.5)
            if w_.sum() < 10: ISLR['islands'].append(dict(name=nm_, mode='shift-skipped (no tile land)')); continue
            _md = float(np.median(L_[w_])); z_ = (L_ - _md) / max(1.4826 * float(np.median(np.abs(L_[w_] - _md))), 1e-6)   # robust z (the hypsometric tint is skewed)
            fac_ = np.clip(_cm + z_ * _cs, 0.62, 1.04)[..., None]
            new_ = np.clip(ICE_RGB * fac_, 0, 255)
            al_ = (a_[y0_:y1_, x0_:x1_] * np.clip(lm_, 0, 1))[..., None]   # clipped to the SCAR footprint; footprint gaps keep the flat ice patch
            bw_ = base[y0_:y1_, x0_:x1_, :3]; base[y0_:y1_, x0_:x1_, :3] = bw_ * (1 - al_) + new_ * al_
            ISLR['islands'].append(dict(name=nm_, mode='shift', shift_px=[sx_, sy_], shift_m=[dxm_, dym_], px_oversampled=int(w_.sum()), footprint_px=int((a_ > 0.5).sum())))
        del _ds_, _rel, _rl
    RLIGHT = None
    if os.environ.get('V3_REMA_LIGHT'):   # 2026-10-17 production (approved Antarctic recipe, ported from qa/adelie_fix/v3_wonky/_work/render_polar_v3_work.py): REMA v2 relief,
        # 100 m mosaic everywhere + 32 m staged tiles (rock/coast/eco +5 km) feathered over 1.5 km (smoothstep), single light from page 315 for ice and rock
        # (V3_REMA_NO_TILE_MIX=1); module rema_light_feather_hypso.py also exports the orthometric heights + shade for V3_ROCK_HYPSO
        sys.path.insert(0, os.environ.get('ECOREGIONS_MAPS', os.path.dirname(os.path.abspath(__file__)))); rema_light = __import__(os.environ.get('V3_REMA_MODULE', 'rema_light_feather_hypso'))
        _rel_, _ = render([T['Relief']], rect, ww, hh, True)
        base, RLIGHT = rema_light.apply(base, rect, ww, hh, res / OS, PROJ, ROT, ice=ice, shelf=shelf, sea=sea, ecom=ecom, tile_relief=_rel_, dem_terrarium=dem,
                                        dem_path=os.environ['V3_REMA_LIGHT'], fill_path=os.environ.get('V3_REMA_FILL', os.environ.get('V3_REMA_DEM', 'rema_mosaic_500m_v2.0_filled_cop30_dem.tif')), diag=os.environ.get('V3_REMA_DIAG'), mode='R')
        del _rel_
        if getattr(rema_light, 'LAST_ROCK_SHADE', None) is not None: ROCK_SHADE_OVERRIDE = rema_light.LAST_ROCK_SHADE; globals()['ROCK_SHADE_OVERRIDE'] = ROCK_SHADE_OVERRIDE
        for _k_, _g_ in (('LAST_EL', 'ROCK_EL_OVERRIDE'), ('LAST_ROCK_SHADE_TILE', 'ROCK_SHADE_HYPSO_OVERRIDE')):   # V3_ROCK_HYPSO inputs
            if getattr(rema_light, _k_, None) is not None: globals()[_g_] = getattr(rema_light, _k_)
        _rss('rema')
    ROCKN = None; VISROCK = None; VISOUT = None; VRINFO = None
    _HYP = os.environ.get('V3_ROCK_HYPSO', '0') not in ('', '0', 'off')   # 2026-10-17 Z3lvs + ACB: rock coloured by height with the maps-for-free relief ramp (rockhypso.py); default off
    if _HYP:
        sys.path.insert(0, os.environ.get('ECOREGIONS_MAPS', os.path.dirname(os.path.abspath(__file__)))); import rockhypso
        _hel = globals().get('ROCK_EL_OVERRIDE'); _hsrc = 'REMA light module (orthometric, EGM2008)'
        if _hel is None: _hel, _hsrc = rockhypso.rema_el(rect, ww, hh, PROJ); _hsrc = f'{_hsrc} bilinear - EGM2008 N'
        _hsh = globals().get('ROCK_SHADE_HYPSO_OVERRIDE')
        if _hsh is None: _hsh = globals().get('ROCK_SHADE_OVERRIDE')
        if _hsh is None: _hsh = np.clip(1.0 + 0.5 * hs, 0.7, 1.12)
        _hrgb = np.clip(rockhypso.colour(_hel) * _hsh[..., None], 0, 255)
        _cdl = os.environ.get('V3_ROCK_HYPSO_CAP_DL', '6'); _CAPDL = 0.0 if _cdl in ('', '0', 'off') else float(_cdl)   # 2026-10-17 art director: sunlit-rock cap, rock L* <= local ice L* - 6 (rockhypso.cap_to_ice); default 6 with HYPSO
    if os.environ.get('V3_ROCK_NEUTRAL', '1' if os.environ.get('V3_ANTARCTIC_FIX') else '0') not in ('', '0', 'off') or _HYP:   # 2026-10-17 rock ruling: one neutral rock colour, no green
        if _s60 is None:
            _a6, _ = render([mem([Polygon([to3031(lon, -60.0) for lon in np.linspace(-180, 180, 721)]).intersection(fr.buffer(res * 50))], 's60', simple('0,0,0,255'))], rect, ww, hh, True); _s60 = _a6[..., 3] > 127; del _a6
        _rgb = base[..., :3]; _L = _rgb @ np.array([0.299, 0.587, 0.114], np.float32)
        # inside the ecoregions: tile rock colours (green lowland, yellow/orange/brown hypsometric) -> ROCK_RGB, tile luminance as shading
        _w = np.clip((np.maximum(_rgb[..., 0], _rgb[..., 1]) - _rgb[..., 2] - 4.0) / 14.0, 0, 1) * (_s60 & ecom & ~sea) * (0.0 if (SCARC and SCARC.get('inside_ecoregions')) else 1.0)   # neutral/bluish greys (ice, water) -> 0
        _core = _w > 0.9; import stripctx; _Lr = float(stripctx.val('rock_lum_ref', lambda: float(np.median(_L[_core])) if _core.sum() > 50 else float(ROCK_RGB @ np.array([0.299, 0.587, 0.114]))))   # frame-level (strip mode: whole-map pass)
        _f = np.clip(1.0 + 0.8 * (_L - _Lr) / max(_Lr, 1.0), 0.72, 1.15)
        ROCKCAP = None
        if _HYP and _CAPDL > 0:   # cap on the hypso rock colour BEFORE compositing (base = ice etc. without rock); L* only, a*/b* kept; 1.8 shade amplitude untouched below the cap
            _rka = np.zeros_like(_w) if _rk_a is None else _rk_a * (_s60 & ~sea & (np.ones_like(ecom) if (SCARC and SCARC.get('inside_ecoregions')) else ~ecom))
            ROCKCAP = rockhypso.cap_to_ice(_hrgb, _rgb, np.maximum(_rka, _w), ice & ~shelf & ~sea, dl=_CAPDL, os_=OS, r_out=float(os.environ.get('V3_ROCK_HYPSO_CAP_R', '7')),
                                           min_n=int(os.environ.get('V3_ROCK_HYPSO_CAP_MIN_N', '20')), shelf_ok=shelf & ~sea, diag=os.environ.get('V3_ROCK_HYPSO_CAP_DIAG')); del _rka
        _w = _w[..., None]; base[..., :3] = _rgb * (1 - _w) + (_hrgb if _HYP else np.clip(ROCK_RGB * _f[..., None], 0, 255)) * _w
        ROCKN = dict(rock_rgb='#%02X%02X%02X' % tuple(int(v) for v in ROCK_RGB), inside_ecoregions_px_oversampled=int((_w[..., 0] > 0.5).sum()), lum_ref=round(_Lr, 1),
                     rule='inside the Antarctic ecoregions (S of 60S) every tile rock colour -> one neutral grey-brown, shaded by the tile luminance; outside: SCAR ADD rock outcrops in the same colour (no outline)')
        if ROCKCAP is not None: ROCKN['hypso_cap'] = ROCKCAP
        del _w, _f, _core
        if _rk_a is not None:   # outside the ecoregions: SCAR rock outcrops (anti-aliased) in the same colour, hillshade-shaded, no outline
            _rf = globals().get('ROCK_SHADE_OVERRIDE')
            _rf = _rf if _rf is not None else np.clip(1.0 + 0.5 * hs, 0.7, 1.12)
            _ra = (_rk_a * (_s60 & ~sea & ((np.ones_like(ecom)) if SCARC.get('inside_ecoregions') else ~ecom)))[..., None]
            _b0 = base[..., :3].copy() if _VR else None
            base[..., :3] = base[..., :3] * (1 - _ra) + (_hrgb if _HYP else np.clip(ROCK_RGB * _rf[..., None], 0, 255)) * _ra
            if _b0 is not None:
                _rss('visrock_masks')
                import visrock; VISROCK, VISOUT = visrock.masks(base[..., :3], _b0, _ra[..., 0], W, H); del _b0
            if _HYP:
                _rm = _ra[..., 0] > 0.5; _he = _hel[_rm]; _hf = np.isfinite(_he); _J = rockhypso.ramp()[2]
                _g = rockhypso.colour(_he); _green = (_g[:, 1] > _g[:, 0] + 5) & (_g[:, 1] > _g[:, 2])
                ROCKN['hypso'] = dict(ramp=os.environ.get('V3_ROCK_HYPSO_RAMP', rockhypso.RAMP_DEFAULT), heights=_hsrc, rock_px_oversampled=int(_rm.sum()),
                    el_m_p0_p1_p50_p99_p100=[round(float(np.percentile(_he[_hf], q)), 1) for q in (0, 1, 50, 99, 100)] if _hf.any() else None,
                    nodata_px=int((~_hf).sum()), below0_px=int((_he[_hf] < 0).sum()), green_share=round(float(_green.mean()), 4) if _rm.any() else None,
                    shade_p1_p50_p99=[round(float(np.percentile(_hsh[_rm], q)), 3) for q in (1, 50, 99)] if _rm.any() else None,
                    rule='rock RGB = mff relief ramp(orthometric height) x hillshade (flat = 1); height < 0 / nodata -> lowest land colour')
                np.save(os.environ['V3_ROCK_HYPSO_DIAG'], np.stack([_hel, _ra[..., 0], _hsh]).astype(np.float32)) if os.environ.get('V3_ROCK_HYPSO_DIAG') else None
                del _rm, _he, _hf, _g, _green
            ROCKN['outside_scar_rock_px_oversampled'] = int((_ra[..., 0] > 0.5).sum()); del _ra, _rf
        del _rgb, _L
        if _HYP: del _hrgb, _hel, _hsh
    RDET = None
    if os.environ.get('V3_REMA_DETAIL'):   # opt-in (2026-10-17 export-size test): light REMA fine-relief detail multiplied UNDER the tiles' own colour/shading (high-pass only, never replaces them)
        from osgeo import gdal; gdal.UseExceptions(); _px = res / OS
        _wd = gdal.Warp('', os.environ['V3_REMA_DETAIL'], format='MEM', dstSRS=(PROJ or 'EPSG:3031'), outputBounds=(rect.xMinimum(), rect.yMinimum(), rect.xMaximum(), rect.yMaximum()),
                        width=ww, height=hh, resampleAlg='cubic', srcNodata=-9999, dstNodata=np.nan, multithread=True)
        _dr = _wd.GetRasterBand(1).ReadAsArray().astype(np.float32); del _wd
        _ok = np.isfinite(_dr); _dr = np.where(_ok, np.maximum(_dr, 0), 0)
        _hr = hillshade(_dr, _px); del _dr
        _sig_m = float(os.environ.get('V3_REMA_DETAIL_SIGMA_M', '1000'))   # detail coarser than this is already in the tiles / Terrarium -> removed (high-pass)
        _det = _hr - ndi.gaussian_filter(_hr, _sig_m / _px); del _hr
        _k = float(os.environ.get('V3_REMA_DETAIL_K', '0.25'))
        _land = _ok & ~sea
        _f = np.clip(1.0 + _k * _det, 0.8, 1.12); _f[~_land] = 1.0
        base[..., :3] = np.clip(base[..., :3] * _f[..., None], 0, 255)
        RDET = dict(file=os.environ['V3_REMA_DETAIL'], k=_k, highpass_sigma_m=_sig_m, px_m=round(_px, 1), land_px_oversampled=int(_land.sum()), factor_sd=round(float(_f[_land].std()), 4),
                    note='REMA v2 (Howat et al. 2022, doi:10.7910/DVN/EBW8UC, CC BY 4.0) hillshade high-pass x tiles colour; sea untouched'); del _det, _f, _land, _ok
    gapfill = dict(px=0, note='v3: replaced by Natural Earth ice-shelf fill')
    seaW = np.asarray(Image.fromarray(sea.astype(np.uint8) * 255).resize((W, H), Image.BILINEAR)) > 127 if os.environ.get('V3_DOT_GRID') else None   # sea mask at output px (grid dots)
    LANDR = ~sea if os.environ.get('V3_OUTLINE_MODE') == 'ring' else None   # ring mode: land = not painted sea (SCAR ADD coastline south of 60S)
    del dem, hs, shade, col, ice, sea, rgbf; gc.collect()
    adm, e2 = render([T['Admin']], rect, WO, HO, True); adm, nred = no_cities(adm)
    ar_ = adm[..., :3].astype(np.int16); grey = (adm[..., 3] > 0) & (ar_.min(2) >= 150) & (ar_.max(2) - ar_.min(2) <= 16)
    adm[grey, :3] = 128; adm[grey, 3] = 178
    # maps-for-free Admin draws the 180-deg date line; it is not a border -> mask a 4 px corridor along it
    dl = shapely.LineString([to3031(180, la) for la in np.linspace(-60, -89.9, 200)]).buffer(2.0 * res / OS * OS)
    dm, _ = render([mem([dl], 'dl', simple('0,0,0,255'))], rect, ww, hh, True); adm[dm[..., 3] > 0] = 0; del dm
    if z - 7 >= 2:   # Admin tiles are capped at z7; enlarged >= 4x the Antarctic coastline turns into blocky dashes -> drop it (no land borders here)
        adm[...] = 0; warns.append(f'Admin layer (coastline only) dropped: z7 tiles would be enlarged {2 ** (z - 7)}x at tile zoom {z}')
    ADMFIX = None
    if os.environ.get('V3_ADMIN_MASK'):   # opt-in (2026-10-17 tile coastline fix): clear the maps-for-free Admin coastline inside vetted polygons (tile coastline offset from SCAR ADD)
        _am = rot3031(_gpkg_union(os.environ['V3_ADMIN_MASK']))
        _amm, _ = render([mem([_am.intersection(fr.buffer(res * 50))], 'admm', simple('0,0,0,255'))], rect, WO, HO, True); _amm = _amm[..., 3] > 0
        ADMFIX = dict(mask=os.environ['V3_ADMIN_MASK'], cleared_px_oversampled=int(((adm[..., 3] > 0) & _amm).sum())); adm[_amm] = 0; del _amm
        if os.environ.get('V3_ADMIN_REDRAW'):   # redraw the true (SCAR ADD) coastline there in the Admin coastline style (grey 128, alpha 178)
            _ar = rot3031(_gpkg_union(os.environ['V3_ADMIN_REDRAW']))
            _lsym = QgsFillSymbol(); _lsym.deleteSymbolLayer(0); _sl = QgsSimpleLineSymbolLayer(QColor(128, 128, 128, 255), float(os.environ.get('V3_ADMIN_REDRAW_W', '1.0')) * OS); _sl.setWidthUnit(PX); _lsym.appendSymbolLayer(_sl)
            _arl, _ = render([mem([_ar.intersection(fr.buffer(res * 50))], 'adr', _lsym)], rect, WO, HO, True)
            _a = (_arl[..., 3].astype(np.float32) * 178 / 255).astype(np.uint8); _k = _a > adm[..., 3]
            adm[_k, :3] = 128; adm[_k, 3] = _a[_k]; ADMFIX['redraw'] = os.environ['V3_ADMIN_REDRAW']; del _arl, _a, _k
    if SCARC is not None:   # one coastline: Admin-tile coastline cleared south of 60S, the SCAR ADD ice front drawn there in the Admin coastline style
        SCARC['admin_coast_cleared_px_oversampled'] = int(((adm[..., 3] > 0) & _s60).sum()); adm[_s60] = 0
        _lsym = QgsFillSymbol(); _lsym.deleteSymbolLayer(0); _sl = QgsSimpleLineSymbolLayer(QColor(128, 128, 128, 255), float(os.environ.get('V3_SCAR_LINE_W', '1.0')) * OS); _sl.setWidthUnit(PX); _lsym.appendSymbolLayer(_sl)
        _arl, _ = render([mem([SCAR_LINE.intersection(fr.buffer(res * 50))], 'scarline', _lsym)], rect, WO, HO, True)
        _a = (_arl[..., 3].astype(np.float32) * 178 / 255).astype(np.uint8); _k = (_a > adm[..., 3]) & _s60
        adm[_k, :3] = 128; adm[_k, 3] = _a[_k]; SCARC['line_px_oversampled'] = int(_k.sum()); del _arl, _a, _k
    _rss('adm')
    GR = 12 * res * SCALE   # speckled regions: one outline around patches merged at ~12 output px; patches themselves get a light fill
    # 2026-10-17 green_patch QA: grouping buffer only when it is drawn (not with V3_STROKE_INSIDE, the production recipe); output unchanged.
    # The 12 px round buffer of the full TAM boundary cost ~3.3 GB even for a 640x400 crop (GEOS), and the result was never used with STROKE_INSIDE.
    pf, _ = render([mem(gl, 'pf', simple('%d,%d,%d,%d' % (LINE_RGB + (PATCH_ALPHA,))))], rect, ww, hh, True)
    # explicit cased outline symbol (white casing under the navy core), widths scaled for the oversampled render
    osym = QgsFillSymbol(); osym.deleteSymbolLayer(0)
    for col_, wid_ in ((CASE_RGB, LW + 2 * CAS), (LINE_RGB, LW)):
        sl_ = QgsSimpleLineSymbolLayer(QColor(*col_, 255), wid_ * OS); sl_.setWidthUnit(PX); sl_.setPenJoinStyle(Qt.RoundJoin); osym.appendSymbolLayer(sl_)
    _RING = None; _VRFIN = None; _VRD = None
    if os.environ.get('V3_OUTLINE_MODE') == 'ring':   # ACB ruling 2026-10-17 (outlinelib.ring): ring outside each patch for scattered-outcrop ecoregions, else inside-only
        import outlinelib
        _fa, e3 = render([mem(gl, 'fi', simple('0,0,0,255'))], rect, ww, hh, True); _fin = _fa[..., 3] > 127; del _fa
        if _VR and VISROCK is not None and LANDR is not None:   # 2026-10-18 visible-rock outline (visrock.py; RESOLVE never draws the ring)
            import visrock
            _rm_ = lambda geom_, nm_: (render([mem([geom_.intersection(fr.buffer(res * 50))], nm_, simple('0,0,0,255'))], rect, ww, hh, True)[0][..., 3] > 127) if not geom_.is_empty else np.zeros((hh, ww), bool)
            _vbb = os.environ.get('V3_RING_REGION_BBOX', ''); _km = float(os.environ.get('V3_RING_REGION_KM', '15'))
            if _vbb:
                _bb = [float(v) for v in _vbb.split(',')]; _bp = shapely.segmentize(box(*_bb), 0.05)
                _reg, _ri_ = visrock.region(LANDR, bbox_m=_rm_(stransform(to3031, _bp), 'vr_bbox'))
            else:
                _Pm = _Bm = _Xz = _Uo = _Ux = None; _bri = None   # 04:0x designers' override boundary (boundref.py, data/boundary_ref; e.g. 126_127_spine.gpkg zone126 -> 126, complement -> 127)
                if os.environ.get('V3_BOUNDARY_REF', '1') not in ('0', 'off', ''):
                    import boundref; _br = boundref.territory(ECO, to3031)
                    if _br:
                        _Pm = _rm_(shapely.make_valid(_br['P']), 'vr_p'); _Bm = _rm_(shapely.make_valid(_br['partner_geom']), 'vr_pb') if _br.get('partner_geom') is not None else None
                        _bri = dict(mode=_br['mode'], file=os.path.basename(_br['file']), partner=_br['partner'], territory_px=int(_Pm.sum())); print('BOUNDARY_REF', _bri, flush=True)
                    _Xz = _Uo = _Ux = None   # 04:2x: other ecoregions' override zones + gap rule (unassigned_rock_nearest.gpkg; overrides applied first)
                    _fz = boundref.foreign_zones(ECO, to3031); _Xz = _rm_(shapely.make_valid(_fz), 'vr_xz') if _fz is not None else None
                    _ua = boundref.unassigned(ECO, to3031, fr.buffer(res * 50), P=(_br['P'] if _br else None), partner=(_br['partner'] if _br else None), zone=(_br.get('zone') if _br else None), domain=(_br.get('domain') if _br else None))
                    if _ua:
                        _Uo = _rm_(shapely.make_valid(_ua['own']), 'vr_uo') if _ua['own'] is not None else None; _Ux = _rm_(shapely.make_valid(_ua['other']), 'vr_ux') if _ua['other'] is not None else None
                        import visrock as _vrx; _vrx.FIX[:] = [(_rm_(shapely.make_valid(_ua['fix_own']), 'vr_fo') if _ua.get('fix_own') is not None else None), (_rm_(shapely.make_valid(_ua['fix_other']), 'vr_fx') if _ua.get('fix_other') is not None else None)]   # 08:2x active fix pieces
                    print('BOUNDARY_RULES', dict(foreign_zone_px=(int(_Xz.sum()) if _Xz is not None else 0), gap_own=(_ua or {}).get('n_own'), gap_other=(_ua or {}).get('n_other')), flush=True)
                _Tm = _rm_(G_RES, 'vr_t'); _Rm = _rm_(G_RES.buffer(_km * 1000.0), 'vr_b')
                _Om = (_rm_(unary_union(OTH_RES).buffer(0), 'vr_o') & ~_Tm) if OTH_RES else np.zeros_like(_Tm)
                _fkm = float(os.environ.get('V3_RING_REGION_FAR_KM', '0') or 0); _Fm = _rm_(G_RES.buffer(_fkm * 1000.0), 'vr_f') if _fkm > _km else None
                _reg, _ri_ = visrock.region(LANDR, _Tm, _Rm, _Om, Fm=_Fm, px_km=res / OS / 1000.0, Pm=_Pm, Bm=_Bm, Xz=_Xz, Uo=_Uo, Ux=_Ux, clip_to_P=bool(locals().get('_br') and _br.get('mode') == 'banded zone')); _ri_['far_km'] = _fkm if _Fm is not None else None; _ri_['boundary_ref'] = _bri; _OmK = _Om & ~_reg; del _Tm, _Rm, _Om
            _xbb = os.environ.get('V3_RING_REGION_EXCLUDE_BBOX', '')   # e.g. eco 129: South Orkney (RESOLVE data error, all its rock belongs to 131)
            if _xbb: _reg = _reg & ~_rm_(stransform(to3031, shapely.segmentize(unary_union([box(*[float(v) for v in _q.split(',')]) for _q in _xbb.split(';') if _q.strip()]), 0.05)), 'vr_x')
            _rss('visrock_region'); _fin, _vi = visrock.keep(VISROCK, VISOUT, _reg, W, H, Om=locals().get('_OmK') if not _vbb else None); _vi['exclude_bbox'] = _xbb or None; _VRFIN = _fin
            if os.environ.get('V3_RING_VR_DIAG'): np.savez_compressed(os.environ['V3_RING_VR_DIAG'], visrock=VISROCK, region=_reg, kept=_fin, visout=VISOUT, land=LANDR)
            if os.environ.get('V3_STRIP_DUMP'):
                _VRD = dict(visrock=VISROCK, visout=VISOUT, bbox=bool(_vbb), Rm=(_rm_(stransform(to3031, _bp), 'vr_bbox') if _vbb else _rm_(G_RES.buffer(_km * 1000.0), 'vr_b')),
                            Tm=(None if _vbb else _rm_(G_RES, 'vr_t')), Om=(None if _vbb else ((_rm_(unary_union(OTH_RES).buffer(0), 'vr_o') & ~_rm_(G_RES, 'vr_t')) if OTH_RES else np.zeros((hh, ww), bool))),
                            Xm=(_rm_(stransform(to3031, shapely.segmentize(unary_union([box(*[float(v) for v in _q.split(',')]) for _q in _xbb.split(';') if _q.strip()]), 0.05)), 'vr_x') if _xbb else None),
                            Fm=(None if _vbb else _Fm), Pm=locals().get('_Pm'), Bm=locals().get('_Bm'), Xz=locals().get('_Xz'), Uo=locals().get('_Uo'), Ux=locals().get('_Ux'), clipP=bool(locals().get('_br') and locals()['_br'].get('mode') == 'banded zone'))
            VRINFO = dict(region_bbox=_vbb or None, region_km=_km, **_ri_, **_vi); del _reg
        _rss('ring')
        _RING = outlinelib.ring_from_env(_fin, LANDR, LW, CAS, OS, LINE_RGB, CASE_RGB, is_main=(kind == 'main')); del _fin
    _LANDR_D = LANDR; LANDR = None
    if _RING is not None and _RING[0] is not None:
        ln = np.clip(_RING[0], 0, 255).astype(np.uint8); STROKE = _RING[1]
    elif os.environ.get('V3_STROKE_INSIDE') or _RING is not None:   # ring mode falls back to inside-only for continuous ecoregions; opt-in (2026-10-17 coast-flush, ACB): the outline never spills past the polygon edge
        if _VRFIN is not None: _fin = _VRFIN   # visible-rock outline: inside-only fallback strokes the same rock mask
        else: _fa, e3 = render([mem(gl, 'fi', simple('0,0,0,255'))], rect, ww, hh, True); _fin = _fa[..., 3] > 127; del _fa
        _d = ndi.distance_transform_edt(_fin); _c, _w = CAS * OS, LW * OS
        _lab, _n = ndi.label(_fin, np.ones((3, 3), bool))
        _mx = np.r_[0, ndi.maximum(_d, _lab, np.arange(1, _n + 1))] if _n else np.zeros(1)
        _tiny = _mx < (LW + 2 * CAS) * OS * 0.75; _tiny[0] = False   # no room for casing+ring+casing with a visible hole -> dot
        _core = _fin & (_d > _c) & (_d <= _c + _w) & ~_tiny[_lab]
        _casm = _fin & ~_core & (_d <= 2 * _c + _w) & ~_tiny[_lab]
        _ln = np.zeros((hh, ww, 4), np.float32); _ln[_casm, :3] = CASE_RGB; _ln[_casm, 3] = 255; _ln[_core, :3] = LINE_RGB; _ln[_core, 3] = 255
        _r0 = float(os.environ.get('V3_TINY_DOT_R', str((LW + 2 * CAS) / 2))) * OS; _nd = 0
        if _tiny.any():
            _objs = ndi.find_objects(_lab)
            for _i in np.nonzero(_tiny)[0]:
                _s_ = _objs[_i - 1]; _m = _lab[_s_] == _i; _ys, _xs = np.nonzero(_m)
                if max(np.ptp(_ys), np.ptp(_xs)) > 3 * _r0:   # elongated thin strip: keep its shape, solid, thickened to a 2 r0 stroke (casing edge)
                    _p = int(_r0 + 3); _y0, _y1 = max(0, _s_[0].start - _p), min(hh, _s_[0].stop + _p); _x0, _x1 = max(0, _s_[1].start - _p), min(ww, _s_[1].stop + _p)
                    _mw = _lab[_y0:_y1, _x0:_x1] == _i; _S = ndi.distance_transform_edt(~_mw) <= max(0.0, _r0 - _mx[_i]); _S |= _mw
                    _Si = ndi.distance_transform_edt(_S) > _c; _cur = _ln[_y0:_y1, _x0:_x1]
                    _cur[_S & ~_Si, :3] = CASE_RGB; _cur[_Si, :3] = LINE_RGB; _cur[_S, 3] = 255; _nstrip = locals().get('_nstrip', 0) + 1; continue
                _cy, _cx = _ys.mean() + _s_[0].start, _xs.mean() + _s_[1].start; _R = max(math.sqrt(_m.sum() / math.pi), _r0)
                _y0, _y1 = int(max(0, _cy - _R - 3)), int(min(hh, _cy + _R + 4)); _x0, _x1 = int(max(0, _cx - _R - 3)), int(min(ww, _cx + _R + 4))
                _Y, _X = np.mgrid[_y0:_y1, _x0:_x1]; _dd = np.hypot(_Y - _cy, _X - _cx)
                _ao = np.clip(_R - _dd + 0.5, 0, 1); _ai = np.clip((_R - _c) - _dd + 0.5, 0, 1)
                _rgbp = CASE_RGB * (1 - _ai[..., None]) + np.array(LINE_RGB) * _ai[..., None]; _al = np.maximum(_ao, _ai) * 255
                _cur = _ln[_y0:_y1, _x0:_x1]; _a2 = _al[..., None] / 255
                _cur[..., :3] = _rgbp * _a2 + _cur[..., :3] * (1 - _a2); _cur[..., 3] = np.maximum(_cur[..., 3], _al); _nd += 1
        ln = _ln.astype(np.uint8); STROKE = dict(mode='inside-only (casing at the polygon edge, no grouping buffer)', parts=int(_n), tiny_dots=int(_nd), tiny_strips=int(locals().get('_nstrip', 0)), tiny_rule=f'max inside distance < 0.75 x (LW + 2 casing) -> compact parts: solid dot r = max(equal-area r, {_r0 / OS:.2f} px); elongated parts (> 3 r): own shape filled solid, thickened to 2 r'); del _d, _lab, _fin, _core, _casm, _ln
    else:
        grp = g.buffer(GR, join_style=1).buffer(-GR * 0.6, join_style=1).intersection(fr.buffer(res * 50))
        ln, e3 = render([mem([grp], 'o', osym)], rect, ww, hh, True); STROKE = None
    if _RING is not None and _RING[0] is None and STROKE is not None: STROKE['ring_rule'] = _RING[1]   # not scattered -> inside-only
    la_ = np.maximum(pf[..., 3], ln[..., 3])   # alpha from the ORIGINAL line layer (the old one-liner took it from the already-replaced array -> line lost)
    ln = over(pf.astype(np.float32).copy(), ln.astype(np.float32)).astype(np.uint8); ln[..., 3] = la_; del la_
    if os.environ.get('V3_STRIP_DUMP'):   # 2026-10-18 strip mode: outline inputs + pre-outline composite (strips.py draws outline / dots globally)
        import stripctx; _fg_, _ = render([mem(gl, 'fi', simple('0,0,0,255'))], rect, ww, hh, True)
        stripctx.dump_strip(os.environ['V3_STRIP_DUMP'], kind='polar', baseadm=over(base.astype(np.float32), adm.astype(np.float32)), fin_geom=_fg_[..., 3] > 127, land=_LANDR_D, pf=pf,
            fm=fm, seaw=seaW, mode=os.environ.get('V3_OUTLINE_MODE', ''), stroke_inside=bool(os.environ.get('V3_STROKE_INSIDE')), OS=OS, W=W, H=H, AW=ww, AH=hh, LW=LW, CAS=CAS, SCALE=SCALE, px_km=res / OS / 1000.0,
            LINE_RGB=LINE_RGB, CASE_RGB=CASE_RGB, is_main=(kind == 'main'), speck_rings=bool(os.environ.get('V3_SPECK_RINGS') and kind == 'main'), **(_VRD or {})); del _fg_
    comp = over(over(base.astype(np.float32), adm.astype(np.float32)), ln.astype(np.float32))
    img = np.array(down(np.clip(comp, 0, 255).astype(np.uint8)))
    img[..., 3] = 255
    e1 += e3
    warns += e1 + e2
    # seam/artifact probe: transparent-or-background white pixels outside Rock and Ice / cap are tile gaps
    # 2026-10-17 Commons naming (upload bot / PLAN §7): polar files carry ' (South Pole Projection)'; bare titles are reserved for the north-up standard pair.
    # Every polar output carries the suffix (2026-10-17, no ECO 134 exception). V3_POLAR_TITLE_SUFFIX overrides ('' = bare, for reproducing old files only).
    _suf = os.environ.get('V3_POLAR_TITLE_SUFFIX', ' (South Pole Projection)')
    title = f'{TITLE} - Relief Map' + (' Zoom' if kind == 'zoom' else '') + _suf
    DINFO = None
    if os.environ.get('V3_DOT_GRID'):   # 2026-10-17 grid dots (dotlib), under the rings, never on sea; size/spacing/inset/halo via env
        import dotlib
        dl_, DINFO = dotlib.grid_dots(fm, seaW, LINE_RGB, size=SCALE * float(os.environ.get('V3_DOT_SIZE', '3.5')), spacing=SCALE * float(os.environ.get('V3_DOT_SPACING', '22')),
                                      inset=SCALE * float(os.environ.get('V3_DOT_INSET', '6')), halo=float(os.environ.get('V3_DOT_HALO', '0.75')), halo_mode=os.environ.get('V3_DOT_HALO_MODE', 'white'), ground=np.asarray(img)[..., :3])
        img = np.array(img); a_ = dl_[..., 3:4].astype(np.float32) / 255; img[..., :3] = np.clip(dl_[..., :3] * a_ + img[..., :3] * (1 - a_) + 0.5, 0, 255).astype(np.uint8)
    RINFO = None
    if os.environ.get('V3_SPECK_RINGS') and kind == 'main':   # Rev 4 callout rings (main only)
        sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import ringlib
        R_, RINFO = (ringlib.find_rings_density(fm, 12, 40, int(os.environ.get('V3_RINGS_MAX', '4'))) if os.environ.get('V3_RING_MODE') == 'density' else ringlib.find_rings(fm, 12, float(os.environ.get('V3_RING_SKIP_NEAR', '0')), float(os.environ.get('V3_RING_CLUSTER', '80')), 40, int(os.environ.get('V3_RINGS_MAX', '0'))))
        RW_, RC_ = float(os.environ.get('V3_RING_W', '4.0')), float(os.environ.get('V3_RING_CASING_PX', '1.0'))   # ring casing uses the outline casing colour
        img = img.copy(); img[..., :3] = ringlib.draw_rings(np.ascontiguousarray(img[..., :3]), R_, LINE_RGB, RW_, RC_, casing_rgb=CASE_RGB)
        RINFO.update(ring_r=40, ring_w=RW_, casing_px=RC_, casing='#%02X%02X%02X' % CASE_RGB, max_rings=int(os.environ.get('V3_RINGS_MAX', '0'))); warns.append(f"speck rings (Rev 4): {len(R_)} ring(s)")
    _rss('save')
    fn = f'{OUT}/{title}.png'; Image.fromarray(np.ascontiguousarray(img[..., :3]), 'RGB').save(fn, optimize=True)   # final PNG is RGB (no alpha)
    PNGOPT = None
    if os.environ.get('V3_OXIPNG'):   # opt-in (2026-10-17): lossless oxipng -o max --strip all + pixel-identity check (final_v3/optimize_png.sh)
        import subprocess as _sp_
        _opt = os.environ.get('PNG_OPTIMIZE', ''); PNGOPT = '';
        if _opt:
            _r = _sp_.run([_opt, fn], capture_output=True, text=True); PNGOPT = _r.stdout.strip() or _r.stderr.strip()
    meta = dict(eco_name=attrs['ECO_NAME'], eco_id=ECO, biome=attrs['BIOME_NAME'], realm=attrs['REALM'], variant=kind, title=title,
                file=fn, saved=True, size=[W, H], crs=(f'{PROJ} (EPSG:3031 rotated about the pole: ' + (f'centre meridian {CENTRE_LON:.3f} deg straight up = north up, east right at the frame centre; Z3lvs rule 2026-10-18)' if NORTHUP else f'centre meridian {CENTRE_LON:.3f} deg straight up to the pole, ocean below; ACB ruling 2026-10-17)') if PROJ else 'EPSG:3031 (Antarctic Polar Stereographic, true scale at 71S)'),
                proj=PROJ or 'EPSG:3031', rotation=(dict(centre_lon=round(CENTRE_LON, 4), rot_ccw_deg_vs_3031=round(ROT, 4), extent_crs='rotated (proj above)', north_up=NORTHUP) if PROJ else None),
                projection_note='rendered in polar stereographic instead of Web Mercator because the ecoregion reaches 87.4S and surrounds the pole',
                tile_zoom=z, ice_tile_zoom=min(z, ICE_Z), water_note='Water layer from z7+z8 stacked (ice shelves are only drawn at z7-8 in maps-for-free)', ice_note='Ice layer from z5: maps-for-free Ice tiles at z6+ are empty over the Ross/Ronne ice shelves', oversample=OS, m_per_px=round(res, 1), extent=[rect.xMinimum(), rect.yMinimum(), rect.xMaximum(), rect.yMaximum()],
                polar_cap_fill=f'tiles end at {MERC_LIM}S; area poleward filled white #FFFFFF (same as the Rock and Ice fill), 0.02 deg overlap',
                source_vector='data/ecoregions2017_corrected.gpkg', seam_180='polygon parts dissolved across the 180-deg meridian before drawing',
                framing=dict(margin=margin, rule=f'margin {margin} on full bbox ({"rotated CRS" if PROJ else "EPSG:3031"})'),
                style=dict(emphasis=EMPH, outline_color='#%02X%02X%02X' % LINE_RGB, outline_color_name=os.environ.get('V3_LINE_NAME', 'fluorescent magenta' if LINE_RGB == (255, 0, 255) else 'custom'), outline_width_px=LW,
                           casing='#%02X%02X%02X' % CASE_RGB + f' {CAS}px/side', patch_fill_alpha=PATCH_ALPHA, demgrid=DEMGRID_INFO, visible_rock_ring=VRINFO, speck_rings=RINFO, style_version='v3 test', outline=((STROKE['mode'] + '; ') if STROKE and str(STROKE.get('mode', '')).startswith('ring') else 'inside-only stroke (casing at the polygon edge, no grouping), solid dots for tiny parts; ' if STROKE else 'grouped: patches merged at 12 px (buffer +12/-7.2 px); ') + (f'patches filled line colour {PATCH_ALPHA / 255:.0%}' if PATCH_ALPHA else 'no patch fill'), sea='NE 10m land + ice shelves mask; Terrarium bathymetry ramp + hillshade', ice='hillshade (AWS Terrarium DEM, zf 2) x ice colour; shelves = NE 10m ice shelves v4.1.0 (PD)',
                           dots='on (magenta, no edge)' if dots else f'dropped: interior inside the outline only {int(interior.sum())} px (< {R.DOTS_MIN_INTERIOR_PX})',
                           raster_parts=int(n), target_area_px=int(fm.sum())),
                rock_and_ice=dict(mode='on', shown=True, edge_outline='kept (speck emphasis; outline drawn on all edges)', layering=LAYER),
                ice_patch=ICEP, island_relief=ISLR, scar_coast=SCARC, rock_neutral=ROCKN, boundary_set=BSET, stroke=STROKE, rema_light=RLIGHT, rema_detail=RDET, export_scale=SCALE, sea_patch=SEAP, admin_fix=ADMFIX, added_outcrops=(dict(file=os.environ['V3_ADD_OUTCROPS'], km2=round(ADDED.area / 1e6, 2)) if ADDED is not None else None),
                cities_removed=dict(red_px=nred), png_optimize=PNGOPT, dot_grid=DINFO, ross_gap_fill=gapfill, warnings=warns, render_s=round(time.time() - t0))
    json.dump(meta, open(fn + '.json', 'w'), indent=1)
    print(kind, z, round(res), dots, n, warns[:3], round(time.time() - t0), 's', flush=True)
    return fn

for k, m in [('main', 2.0), ('zoom', 1.3)]:
    if k in KINDS or not KINDS: variant(k, m)
qa.exitQgis()
