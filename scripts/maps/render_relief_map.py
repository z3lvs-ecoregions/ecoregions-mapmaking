#!/usr/bin/env python3
"""Render one RESOLVE-2017 ecoregion as a Z3lvs-style relief map (maps-for-free tiles + cyan outline + dot fill).
Draw order (bottom -> top): Relief, Ice (maps-for-free tiles) | target dot fill | Rock and Ice (white) |
                            target cyan outline | Water | Admin

Usage (headless):
  QT_QPA_PLATFORM=offscreen python3 render_relief_map.py --name "Zagros Mountains forest steppe"
  QT_QPA_PLATFORM=offscreen python3 render_relief_map.py --id 688 --outdir ./out

Output (since 2026-10-09, mapmaker's consistent rule): a PAIR per ecoregion, both 2784x1704:
  '<Name> Ecoregion - Relief Map.png' (main, regional context) and '<Name> Ecoregion - Relief Map Zoom.png'.
Framing/scale rule:
  * margin = frame / bbox on the binding dimension: main 2.25 (--margin), Zoom 1.3 (--margin-zoom), measured on the
    main mass (largest parts with >= 95% of the area); all parts are kept in frame with >= 1.08 margin, unless
    outliers with <= 2% of the area would force > 1.5x zoom-out (then left out + warning);
  * FRACTIONAL zoom, hit exactly: tiles are rendered 1:1 at the next deeper integer zoom (ceil) and downsampled
    (premultiplied Lanczos, factor 1-2) -> crisp, never upsampled; capped at z11 (deepest tiles: margin then
    larger, flagged). Zoom at < 2^0.25 x the main scale is flagged 'same_or_nearly_same_scale' in the json.
    --integer-zoom restores the old snapped rule. Tile-boundary 1-2 px gaps in big QGIS renders are filled.
Outline colour (per ecoregion, same for main and Zoom): CIEDE2000 between each palette colour and the map pixels
  in a 6-px band each side of the outline; score = 10th percentile (- penalty for white); the worse of main/Zoom
  counts. Cyan #00FFF1 is kept when its score >= 27, else the best colour if it scores >= 5 better. Dots match the
  colour (cyan keeps the fitted #00FFD7 + pink edge; others: same colour, dark/white edge by lightness); dots are
  dropped when the area inside the outline is < 2500 px, 1.5x sparser when it is < 30% of the target area;
  outline 4.4 px (both variants), x1.25 for scattered targets (>= 25 visible parts). All recorded under 'style'.
  * ecoregions (or frames) crossing the antimeridian: the vector is drawn in a Mercator with lon_0=180 from a
    seam-dissolved copy of the polygon; the tile layers are rendered in plain EPSG:3857 as two halves (east of
    180 / west of 180) and stitched -- the lon_0=180 grid is offset by exactly half a world (2^z*128 px), so
    everything stays pixel aligned and no raster reprojection happens;
  * latitudes are clamped to +/-85 deg (Web Mercator limit); polar ecoregions get a warning.

Rock and Ice (RESOLVE ECO_NAME 'Rock and Ice', ECO_ID 0, one global multipolygon of 1824 parts):
  * --rockice on (default since 2026-10-09, mapmaker's consistency rule): always shown, whether or not the
    target touches it; --rockice auto = previous default: shown when the target touches/encloses Rock and Ice, hidden
    otherwise (the published cyan-series Zagros map has none, although Karakoram glaciers are in its frame);
  * when shown it is drawn over the WHOLE frame (as in the 29 published 'added rock/ice' overwrites), opaque white
    (--rockice-color), no outline, above the target dot fill and below the cyan outline, Water and Admin;
  * --hole-outline auto (default): no cyan ring around holes that are >50% Rock and Ice (published behaviour:
    the ring around glacier holes disappears), rings around other holes/enclaves and the exterior are kept.
Style v1 (default since 2026-10-11): magenta #FF00FF core over a black casing (1.5 px per side; 1.0 px on scattered
  targets), dots in the line colour without edge. --color auto keeps magenta unless its cased p10 dE00 (worse of main/
  Zoom) is < 30 and a family colour (yellow, cyan, hot pink; all cased) scores >= 10 better; the reason is written to
  style.color_reason. --legacy-style reproduces the earlier cyan look. Validation: test/v1_validation/.
Cities: the red urban areas and capital markers (palette red 230,0,0 with a 17,17,17 outline) exist only in the
  maps-for-free Admin GIF layer; they are made transparent before downsampling (--keep-cities disables). The relief
  below has no city layer, so the terrain shows through; borders that ran under a city fill have a gap there.
Water: maps-for-free water tiles are blank for the Caspian, Balkhash and Issyk-Kul at z7 and z8 (present at z4-6,
  z9-11); large lakes missing at z7/z8 are filled from z6/z9 (--no-water-fix disables). This is what the
  mapmaker's 'Added Caspian Sea' overwrites patched by hand. Not fixed (source data): the Aral Sea at z7 is drawn
  with its old shoreline in some tiles and dried in the neighbouring ones (hard tile-edge seam).
  * --rockice-edge-outline drop (default): the cyan outline is also removed where Rock and Ice indents the
    target's outer boundary (e.g. Fedchenko in the Pamir), not only around glacier holes; 'keep' restores it.
    Only the Rock-and-Ice parts that touch the target are used, so targets that don't touch it keep a full outline.
Framing extras:
  * --core-frac 0.95: parts are ranked by Mercator area; if the parts holding 95% of the area would allow a
    deeper zoom and the outliers still fit (or are <=2% of the area), the frame uses that zoom, centred on the
    main mass (shifted minimally to keep every part inside where possible). Sidecar key 'framing'.
  * --trim-width (opt-in): narrows very wide margins left/right of tall, narrow targets (width >= height,
    >= 3.8x bbox width), like the published 2322x1704 Yunnan map. Default keeps 2784x1704.
"""
import argparse, json, math, os, sys, unicodedata, re
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
# Default: corrected copy (stray parts removed, see qa/corrections_log.md), built from the mapmaker's own
# ecoregions2017fixed.shp. --original uses the mapmaker's uncorrected shapefile instead.
DEFAULT_SHP = os.environ.get('ECOREGIONS_GPKG') or os.path.join(
    os.environ.get('ECOREGIONS_DATA', os.path.join(HERE, 'data')),
    'ecoregions2017_corrected.gpkg')
ORIGINAL_SHP = os.path.join(HERE, 'user_data/ecoregions2017fixed.shp')
DEFAULT_QML = os.path.join(HERE, 'style/ecoregion_cyan_dots.qml')
W_DEF, H_DEF = 2784, 1704
MARGIN_DEF = 2.25        # main 'Relief Map': frame / bbox on the binding dimension (regional context, mapmaker: ~2-2.5)
MARGIN_ZOOM_DEF = 1.3    # 'Relief Map Zoom' companion: tight on the target
FIT_MIN = 1.08           # every part must still fit with this margin, unless outliers are left out (below)
OUTLIER_ZOOMOUT = 1.5    # leave out outlying parts (<=2% of area) only if keeping them would zoom out by more than this
SAME_SCALE_DZ = 0.25     # Zoom flagged 'same or nearly same scale' when it is less than 2^0.25 = 1.19x deeper than main
ZMIN_F = math.log2(2784 / 256) + 0.01   # world must be wider than the frame
RI_VISIBLE_PX = 150      # Rock and Ice counts as visible (description note) above this many px
# outline colour choice (CIEDE2000 10th percentile vs the map pixels in a band around the outline)
PALETTE = {'cyan': (0, 255, 241), 'magenta': (255, 0, 255), 'pink': (255, 90, 205), 'yellow': (255, 255, 0),
           'white': (255, 255, 255), 'dark': (26, 26, 26)}
# style-study colours: only usable with --color NAME (auto keeps choosing from PALETTE above)
STUDY_COLORS = {'orange': (255, 140, 0), 'amber': (255, 190, 0), 'deepblue': (16, 42, 140), 'ice_navy': (10, 30, 110), 'fpink': (255, 20, 147), 'hotpink': (255, 42, 212), 'violet': (176, 0, 255), 'orangered': (255, 61, 0), 'neongreen': (57, 255, 20), 'zpurple': (128, 0, 255), 'deeppurple': (123, 31, 162)}
ALL_COLORS = {**PALETTE, **STUDY_COLORS}
CASINGS = {'none': None, 'black': (0, 0, 0), 'navy': (10, 22, 72), 'white': (255, 255, 255), 'dark': (30, 20, 15)}
# ---- standard style v1 (2026-10-11): magenta core + black casing + matching dots without edge, city removal on ----
V1_DEFAULT = 'magenta'
V1_FAMILY = ['magenta', 'yellow', 'cyan', 'hotpink']   # all drawn cased; first = default
V1_OK = 30.0             # keep magenta while its cased p10 dE00 (worse of main/Zoom) is at least this ...
V1_SWITCH_GAIN = 10.0    # ... otherwise switch only to a family colour that scores this much better
V1_CASING_PX = 1.5
V1_CASING_PX_SCATTERED = 1.0   # lighter casing on scattered targets (>= SCATTER_PARTS visible parts; core already x1.25)
BAND_PX = 6              # band width each side of the outline
CYAN_OK = 27.0           # keep cyan when its p10 dE00 (worse of main/Zoom) is at least this (calibrated on NW Himalaya)
SWITCH_GAIN = 5.0        # otherwise switch only to a colour that scores this much better
WHITE_PENALTY = 12.0     # white is confusable with admin borders (+100 when Rock and Ice is visible)
SCATTER_PARTS = 25       # >= this many visible parts (each >= SCATTER_MIN_PX) -> thicker outline
SCATTER_MIN_PX = 40
SCATTER_LW_FACTOR = 1.25
DOTS_MIN_INTERIOR_PX = 2500   # dots dropped when the area inside the outline is smaller than this (~25 dots)
DOTS_SPARSE_FRAC = 0.30       # dots made sparser when the interior is < 30% of the target area (thin/complex)
DOTS_SPARSE_FACTOR = 1.5
TRIM_TRIGGER = 4.5   # trim frame width when frame_w / bbox_w exceeds this (Zagros: 3.79 -> untouched)
TRIM_MARGIN = 3.8    # ... to this horizontal margin (Zagros value), never narrower than the frame height
ZMIN, ZMAX = 4, 11
R_EARTH = 6378137.0
O = math.pi * R_EARTH                 # 20037508.34 m, half world width in EPSG:3857
RES0 = 2 * O / 256                    # m/px at zoom 0
MFF = 'https://maps-for-free.com/layer/{lyr}/z%7Bz%7D/row%7By%7D/%7Bz%7D_%7Bx%7D-%7By%7D.{ext}'
TILE_LAYERS = [('Admin', 'admin', 'gif'), ('Ice', 'ice', 'gif'), ('Water', 'water', 'gif'), ('Relief', 'relief', 'jpg')]
MERC180 = ('+proj=merc +a=6378137 +b=6378137 +lat_ts=0 +lon_0=180 +x_0=0 +y_0=0 +k=1 '
           '+units=m +nadgrids=@null +wktext +no_defs')

# ---- canonical style (fitted to the published Zagros map; all sizes in PIXELS at 1:1 tile scale) ----
STYLE = dict(
    line_color=(0, 255, 241, 255),    # #00FFF1 flat outline, drawn ON TOP of the dots
    line_width_px=4.4,
    dot_shape='Circle', dot_size_px=2.5,
    dot_fill=(0, 255, 215, 255),      # #00FFD7 (fitted; slightly greener than the outline)
    dot_stroke=(255, 120, 150, 255),  # #FF7896 (fitted salmon-pink halo)
    dot_stroke_px=0.6,
    dist_x_px=10.207, dist_y_px=10.204, # staggered lattice: odd rows displaced by half dist_x
    clip='CentroidWithin',            # non-'Shape' clip => markers placed individually at sub-pixel positions
    coordref='Feature',
)

_ARAL = json.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'data', 'aral_fix.json')))
ARAL = dict(_ARAL, bbox_merc=[math.radians(57.9) * 6378137.0, 6378137.0 * math.log(math.tan(math.pi / 4 + math.radians(43.2) / 2)),
                              math.radians(62.2) * 6378137.0, 6378137.0 * math.log(math.tan(math.pi / 4 + math.radians(47.1) / 2))])
SMALL = {'and', 'of', 'the', 'in', 'on', 'de', 'del', 'la', 'las', 'los', 'da', 'do', 'dos', 'das', 'y', 'e', 'to', 'for', 'a'}


def title_case(name):
    """'Zagros Mountains forest steppe' -> 'Zagros Mountains Forest Steppe'; keeps small words lower-case,
    capitalises hyphen parts ('semi-desert' -> 'Semi-Desert'), keeps accents and existing capitals."""
    words = name.split(' ')
    out = []
    for i, w in enumerate(words):
        if i > 0 and w.lower() in SMALL:
            out.append(w.lower()); continue
        parts = [p[:1].upper() + p[1:] if p else p for p in w.split('-')]
        out.append('-'.join(parts))
    return ' '.join(out)


def safe_filename(s):
    return re.sub(r'[\\/:*?"<>|#\[\]{}]', '-', s)


def norm(s):
    return unicodedata.normalize('NFKD', s).encode('ascii', 'ignore').decode().lower().strip()


def build_symbol(QgsFillSymbol, QgsSimpleMarkerSymbolLayer, QgsMarkerSymbol, QgsPointPatternFillSymbolLayer,
                 QgsSimpleLineSymbolLayer, Qgis, QColor, Qt, offx=0.0, offy=0.0, st=STYLE):
    PX = Qgis.RenderUnit.Pixels
    sym = QgsFillSymbol(); sym.deleteSymbolLayer(0)
    m = QgsSimpleMarkerSymbolLayer(getattr(Qgis.MarkerShape, st['dot_shape']), st['dot_size_px'])
    m.setSizeUnit(PX); m.setColor(QColor(*st['dot_fill']))
    m.setStrokeColor(QColor(*st['dot_stroke'])); m.setStrokeWidth(st['dot_stroke_px']); m.setStrokeWidthUnit(PX)
    ms = QgsMarkerSymbol(); ms.deleteSymbolLayer(0); ms.appendSymbolLayer(m)
    pp = QgsPointPatternFillSymbolLayer(); pp.setSubSymbol(ms)
    pp.setDistanceX(st['dist_x_px']); pp.setDistanceXUnit(PX)
    pp.setDistanceY(st['dist_y_px']); pp.setDistanceYUnit(PX)
    pp.setDisplacementX(st['dist_x_px'] / 2); pp.setDisplacementXUnit(PX)
    pp.setDisplacementY(0); pp.setDisplacementYUnit(PX)
    pp.setOffsetX(offx); pp.setOffsetXUnit(PX); pp.setOffsetY(offy); pp.setOffsetYUnit(PX)
    pp.setClipMode(getattr(Qgis.MarkerClipMode, st['clip']))
    pp.setCoordinateReference(getattr(Qgis.SymbolCoordinateReference, st['coordref']))
    ln = QgsSimpleLineSymbolLayer(QColor(*st['line_color']), st['line_width_px']); ln.setWidthUnit(PX)
    ln.setPenJoinStyle(Qt.BevelJoin); ln.setPenCapStyle(Qt.SquareCap)
    if st.get('dash'):
        ln.setPenCapStyle(Qt.FlatCap); ln.setUseCustomDashPattern(True)
        ln.setCustomDashVector([float(v) for v in st['dash']]); ln.setCustomDashPatternUnit(PX)
    if st.get('fill') == 'tint':
        from qgis.core import QgsSimpleFillSymbolLayer
        tc = st['tint_color']
        tf = QgsSimpleFillSymbolLayer(QColor(*tc), Qt.SolidPattern, QColor(0, 0, 0, 0), Qt.NoPen)
        sym.appendSymbolLayer(tf)   # light tint instead of dots
    else:
        sym.appendSymbolLayer(pp)   # dots first ...
    if st.get('casing'):            # dark casing under the bright core (cased line)
        cs = QgsSimpleLineSymbolLayer(QColor(*st['casing'], 255), st['line_width_px'] + 2 * st['casing_px']); cs.setWidthUnit(PX)
        cs.setPenJoinStyle(Qt.BevelJoin); cs.setPenCapStyle(Qt.SquareCap)
        sym.appendSymbolLayer(cs)
    sym.appendSymbolLayer(ln)   # ... outline on top
    return sym


def rgb2lab(rgb):
    """sRGB uint8 (N,3) -> CIELAB D65 (N,3)"""
    c = np.asarray(rgb, float) / 255.0
    c = np.where(c > 0.04045, ((c + 0.055) / 1.055) ** 2.4, c / 12.92)
    M = np.array([[0.4124564, 0.3575761, 0.1804375], [0.2126729, 0.7151522, 0.0721750], [0.0193339, 0.1191920, 0.9503041]])
    xyz = c @ M.T / np.array([0.95047, 1.0, 1.08883])
    f = np.where(xyz > 216 / 24389, np.cbrt(xyz), (24389 / 27 * xyz + 16) / 116)
    return np.stack([116 * f[:, 1] - 16, 500 * (f[:, 0] - f[:, 1]), 200 * (f[:, 1] - f[:, 2])], 1)


def ciede2000(lab1, lab2):
    """CIEDE2000 between lab1 (N,3) and a single colour lab2 (3,)"""
    L1, a1, b1 = lab1[:, 0], lab1[:, 1], lab1[:, 2]
    L2, a2, b2 = lab2
    C1, C2 = np.hypot(a1, b1), math.hypot(a2, b2)
    Cb = (C1 + C2) / 2
    G = 0.5 * (1 - np.sqrt(Cb ** 7 / (Cb ** 7 + 25 ** 7)))
    a1p, a2p = (1 + G) * a1, (1 + G) * a2
    C1p, C2p = np.hypot(a1p, b1), np.hypot(a2p, b2)
    h1p = np.degrees(np.arctan2(b1, a1p)) % 360
    h2p = np.degrees(np.arctan2(b2, a2p)) % 360
    dLp, dCp = L2 - L1, C2p - C1p
    dh = h2p - h1p
    dh = np.where(C1p * C2p == 0, 0, np.where(dh > 180, dh - 360, np.where(dh < -180, dh + 360, dh)))
    dHp = 2 * np.sqrt(C1p * C2p) * np.sin(np.radians(dh / 2))
    Lbp, Cbp = (L1 + L2) / 2, (C1p + C2p) / 2
    hs = h1p + h2p
    hbp = np.where(C1p * C2p == 0, hs, np.where(np.abs(h1p - h2p) <= 180, hs / 2, np.where(hs < 360, (hs + 360) / 2, (hs - 360) / 2)))
    T = (1 - 0.17 * np.cos(np.radians(hbp - 30)) + 0.24 * np.cos(np.radians(2 * hbp)) + 0.32 * np.cos(np.radians(3 * hbp + 6))
         - 0.20 * np.cos(np.radians(4 * hbp - 63)))
    dth = 30 * np.exp(-((hbp - 275) / 25) ** 2)
    Rc = 2 * np.sqrt(Cbp ** 7 / (Cbp ** 7 + 25 ** 7))
    Sl = 1 + 0.015 * (Lbp - 50) ** 2 / np.sqrt(20 + (Lbp - 50) ** 2)
    Sc, Sh = 1 + 0.045 * Cbp, 1 + 0.015 * Cbp * T
    Rt = -np.sin(np.radians(2 * dth)) * Rc
    return np.sqrt((dLp / Sl) ** 2 + (dCp / Sc) ** 2 + (dHp / Sh) ** 2 + Rt * (dCp / Sc) * (dHp / Sh))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    g = ap.add_mutually_exclusive_group(required=True)
    g.add_argument('--name', help='RESOLVE ECO_NAME (case/accent-insensitive exact match)')
    g.add_argument('--id', type=int, help='RESOLVE ECO_ID')
    ap.add_argument('--outdir', default=os.path.join(HERE, 'out'))
    ap.add_argument('--out', help='explicit output path (overrides naming rule)')
    ap.add_argument('--title', help="name part of the title, e.g. 'Sumatran Lowland Rainforests Ecoregion' (default: RESOLVE name title-cased + ' Ecoregion')")
    ap.add_argument('--shp', default=None, help='ecoregion vector file (default: corrected GeoPackage)')
    ap.add_argument('--original', action='store_true', help='use the uncorrected ecoregions2017fixed.shp')
    ap.add_argument('--style', default=DEFAULT_QML, help='QML to apply (built from STYLE and saved here if missing)')
    ap.add_argument('--rebuild-style', action='store_true', help='rebuild QML from STYLE even if it exists')
    ap.add_argument('--size', default=f'{W_DEF}x{H_DEF}')
    ap.add_argument('--variant', choices=['both', 'main', 'zoom'], default='both',
                    help="both (default): '<Name> Ecoregion - Relief Map.png' and '... - Relief Map Zoom.png'")
    ap.add_argument('--margin', type=float, default=MARGIN_DEF, help='main map: frame/bbox ratio on the binding dimension')
    ap.add_argument('--margin-zoom', type=float, default=MARGIN_ZOOM_DEF, help='Zoom map: frame/bbox ratio')
    ap.add_argument('--zoom', type=float, help='force the main map zoom (fractional allowed)')
    ap.add_argument('--zoom-zoom', type=float, help='force the Zoom map zoom (fractional allowed)')
    ap.add_argument('--integer-zoom', action='store_true', help='old rule: snap to integer zoom (1 image px = 1 tile px)')
    ap.add_argument('--color', choices=['auto'] + list(ALL_COLORS), default='auto',
                    help='outline/dot colour; auto = visibility check over the standard palette (study colours only when forced)')
    ap.add_argument('--legacy-style', action='store_true',
                    help='pre-v1 look: auto cyan from the old palette, no casing, fitted cyan dots (study/reference only)')
    ap.add_argument('--casing', choices=list(CASINGS), default=None, help='casing under the outline (default black; none with --legacy-style)')
    ap.add_argument('--dot-edge', choices=['auto', 'dark', 'white', 'none'], default='auto',
                    help='edge of the dots for non-cyan colours (auto: dark for light colours, white for dark ones)')
    ap.add_argument('--weight-step', type=int, default=0, help='v3: thicken the outline core by N steps of 1.1 px (family weight 4.4 px)')
    ap.add_argument('--keep-sea-borders', action='store_true', help='v3: keep Admin-tile boundary pixels over open sea (default: drop those > --sea-border-px from NE 10m land)')
    ap.add_argument('--sea-border-px', type=float, default=10.0, help='v3: distance from NE 10m land (render px) beyond which Admin-tile border pixels are dropped')
    ap.add_argument('--emphasis', type=float, default=None,
                    help='speck emphasis: multiply line width by this factor and use a 2.5 px casing (for targets made of tiny patches, e.g. Antarctic tundra); recorded in style.emphasis')
    ap.add_argument('--casing-px', type=float, default=None,
                    help=f'casing width per side, px (default {V1_CASING_PX}; {V1_CASING_PX_SCATTERED} on scattered targets)')
    ap.add_argument('--color-hex', default=None, help='outline colour as #RRGGBB (overrides --color for the drawn line; blueprint use)')
    ap.add_argument('--casing-hex', default=None, help='casing colour as #RRGGBB (overrides --casing colour; blueprint use)')
    ap.add_argument('--line-width', type=float, default=None, help='exact outline core width in output px (overrides scatter/emphasis/weight-step rules; blueprint use)')
    ap.add_argument('--fix-relief-shards', action='store_true', help='remove flat land-coloured wedges baked into the RELIEF tiles over sea (SRTM/void artefacts, e.g. z10/z11 south of Manus): land-coloured relief components where >= 50%% of the Terrarium DEM is exactly 0 m and none of it is > 50 m are inpainted; logged in relief_shards')
    ap.add_argument('--shard-bbox', default=None, help='--fix-relief-shards: only inside this lon0,lat0,lon1,lat1 box (vetted shard area; keeps coastal deltas/marshes elsewhere untouched)')
    ap.add_argument('--shard-min-px', type=float, default=20, help='--fix-relief-shards: smallest component treated (output px)')
    ap.add_argument('--shard-max-px', type=float, default=4000, help='--fix-relief-shards: largest component treated (output px)')
    ap.add_argument('--fix-water-streaks', action='store_true', help='remove straight horizontal shoreline-coloured lines baked into the WATER tiles inside lake/sea fill (e.g. maps-for-free 45N line across Georgian Bay): rows with fill colour 3 px above and below over >= 95%% of a >= 60 px run; logged in v3.water_streaks')
    ap.add_argument('--fix-sea-streaks', action='store_true', help='sea-border step: also remove thin bright horizontal dashed streaks baked into the RELIEF tiles in NE open ocean (> 20 px from non-ocean); logged in sea_borders.relief_streaks')
    ap.add_argument('--ring-groups', default=None, help='--speck-rings: JSON file [{name, lon, lat, r_km}] of hand-set rings (island groups) instead of automatic speck rings; radius >= --ring-r px')
    ap.add_argument('--ring-shp', default=None, help='--speck-rings: detect specks on this vector file (same ECO_ID) instead of the drawn geometry, e.g. when small parts are drawn as buffered halos')
    ap.add_argument('--speck-rings', action='store_true', help='Rev 4: callout rings around specks (< --ring-speck-px across) on the MAIN map only; see ringlib.py')
    ap.add_argument('--rings-on-zoom', action='store_true', help='approved EXCEPTION: also draw speck rings on the Zoom variant (Admiralty 2026-10-16)')
    ap.add_argument('--ring-speck-px', type=float, default=12); ap.add_argument('--ring-r', type=float, default=40); ap.add_argument('--ring-w', type=float, default=3.0)
    ap.add_argument('--ring-casing-px', type=float, default=1.5); ap.add_argument('--ring-skip-near-px', type=float, default=60); ap.add_argument('--ring-cluster-px', type=float, default=80); ap.add_argument('--ring-metric', choices=['bbox', 'eqdiam'], default='bbox')
    ap.add_argument('--fill', choices=['dots', 'tint', 'none'], default='dots', help='interior: dot pattern (default) or a light tint')
    ap.add_argument('--tint-alpha', type=float, default=0.18, help='tint opacity for --fill tint')
    ap.add_argument('--dash', default=None, help='dash pattern of the core line in px, e.g. "10,6" (casing stays solid)')
    ap.add_argument('--no-aral-border', action='store_true', help='keep the Admin-tile Kazakhstan-Uzbekistan border stub at the pre-1960 Aral shoreline')
    ap.add_argument('--aral-border-width', type=float, default=2.5, help='px at tile resolution for the Natural Earth border across the dried Aral seabed')
    ap.add_argument('--no-aral-fix', action='store_true', help='keep the maps-for-free Aral Sea water tiles (inconsistent shorelines, half-lake at z7/z8)')
    ap.add_argument('--v3-border-grey', type=int, default=128, help='v3: political borders recoloured to this grey')
    ap.add_argument('--v3-border-alpha', type=float, default=0.7, help='v3: political border opacity')
    ap.add_argument('--extent-zoom', help='v3: force the Zoom extent xmin,ymin,xmax,ymax in EPSG:3857')
    ap.add_argument('--halo-px', type=float, default=0, help='v3: buffered casing (halo) around the region in casing colour, px at output scale (thin strips)')
    ap.add_argument('--halo-alpha', type=float, default=0.55)
    ap.add_argument('--marker-px', type=float, default=0, help='v3: ring of this radius (output px) around the region when it is a speck')
    ap.add_argument('--no-outline', action='store_true', help='omit the target outline and dots (texture for draped 3D views)')
    ap.add_argument('--dump-layers', action='store_true', help='also save <png>.layers.npz (background, line alpha, band) for style scoring')
    ap.add_argument('--dots', choices=['auto', 'on', 'off'], default='auto', help='dot fill; auto = dropped/sparser for tiny or thin shapes')
    ap.add_argument('--extent', help='force extent xmin,ymin,xmax,ymax in EPSG:3857 (disables auto framing/snapping)')
    ap.add_argument('--pattern-offset', default='0,0', help='dot lattice offset px "x,y" (cosmetic phase)')
    ap.add_argument('--dpi', type=float, default=96)
    ap.add_argument('--rockice', choices=['auto', 'on', 'off'], default='on',
                    help="RESOLVE 'Rock and Ice' (ECO_ID 0) as a white fill over the whole frame. on (default, mapmaker's "
                         "consistency rule) = always; auto = only when the target borders/encloses Rock and Ice "
                         "(previous default; e.g. the published Zagros map has none); off = never")
    ap.add_argument('--rockice-color', default='255,255,255,255', help='R,G,B[,A] of the Rock and Ice fill')
    ap.add_argument('--allow-upsample', type=float, default=1.0, help='v3 EXCEPTION (explicit Zoom extents only): allow the relief tiles to be upsampled up to this factor beyond z11 (e.g. 2 for an atoll close-up); logged in the json')
    ap.add_argument('--small-boost', type=float, default=0.0, help='TEST: outline parts smaller than 60 output px across drawn this many px heavier (menu: 1.1 = one step)')
    ap.add_argument('--dot-size', type=float, default=None, help='TEST: dot diameter px (default STYLE 2.5)')
    ap.add_argument('--dot-spacing', type=float, default=None, help='TEST: dot lattice spacing px (default STYLE ~10.2)')
    ap.add_argument('--dot-grid', action='store_true', help='2026-10-17: with --fill dots, raster grid dots (dotlib): staggered grid, opaque line-colour dots with a white halo, inset, no dots on water; default --dot-size 3.5 --dot-spacing 22')
    ap.add_argument('--png-rgb', action='store_true', help='write the final PNG as RGB (no alpha); default unchanged')
    ap.add_argument('--oxipng', action='store_true', help='final step: final_v3/optimize_png.sh (oxipng -o max --strip all, pixel-identity verified)')
    ap.add_argument('--dot-mask-tile-water', action='store_true', help='--dot-grid: also keep dots off sea/lagoon water visible in the relief tiles (light-blue px), incl. narrow inlets')
    ap.add_argument('--dot-inset', type=float, default=6.0, help='--dot-grid: whole dot at least this many px inside the polygon')
    ap.add_argument('--dot-halo', default='0.75', help="--dot-grid halo: a number = white halo of that width (old form), or white | dark (#1A1A1A) | auto-map (ONE colour per map: white only on genuinely dark ground or for a clearly lighter dot; else dark) | auto (per dot, deprecated); width --dot-halo-px")
    ap.add_argument('--dot-halo-px', type=float, default=0.75, help='--dot-grid: halo width px when --dot-halo is white/dark/auto')
    ap.add_argument('--dot-color', default=None, help='TEST: dot fill colour name from the palette (default = line colour)')
    ap.add_argument('--merge-px', type=float, default=0.0, help='v3: merge outline parts closer than ~2x this many output px (buffer +d/-d) so clusters of tiny fragments read as one shape instead of a solid blob')
    ap.add_argument('--drop-admin-coast', action='store_true', help='v3 EXCEPTION: drop the dark coastline of the Admin tiles (where it is misregistered against the relief, e.g. Aldabra); logged')
    ap.add_argument('--min-hole-px', type=float, default=14.0, help='v3: holes (lakes/enclaves) whose equivalent diameter is below this many output px get no ring (dense tiny rings merge into solid blobs)')
    ap.add_argument('--hole-outline', choices=['auto', 'all', 'exterior'], default='auto',
                    help='auto = no cyan ring around holes that are mostly Rock and Ice (published behaviour), '
                         'keep it around other holes/enclaves; all = every ring; exterior = exterior rings only')
    ap.add_argument('--rockice-edge-outline', choices=['drop', 'keep'], default='drop',
                    help='drop (default): no cyan outline wherever the target boundary runs along Rock and Ice '
                         '(holes AND indentations of the outer boundary); keep: previous behaviour')
    ap.add_argument('--trim-width', action='store_true',
                    help='opt-in: trim the frame width for narrow targets (frame_w/bbox_w > TRIM_TRIGGER) to '
                         'TRIM_MARGIN x bbox width, min = frame height (precedent: published Yunnan map is 2322x1704)')
    ap.add_argument('--core-frac', type=float, default=0.95,
                    help='main-mass framing: area fraction of the largest parts used to choose zoom/centre')
    ap.add_argument('--keep-cities', action='store_true',
                    help='keep the red urban areas / capital markers of the maps-for-free Admin layer (removed by default)')
    ap.add_argument('--no-water-fix', action='store_true',
                    help='disable the z7/z8 lake fallback (maps-for-free water tiles lack e.g. the Caspian at z7-z8)')
    a = ap.parse_args()
    if a.casing is None: a.casing = 'none' if a.legacy_style else 'black'
    if a.shp is None: a.shp = ORIGINAL_SHP if a.original else DEFAULT_SHP
    W0, H0 = map(int, a.size.lower().split('x'))
    offx, offy = map(float, a.pattern_offset.split(','))

    from qgis.core import (QgsApplication, QgsVectorLayer, QgsRasterLayer, QgsMapSettings, QgsMapRendererParallelJob,
                           QgsRectangle, QgsCoordinateReferenceSystem, QgsCoordinateTransform, QgsProject,
                           QgsSingleSymbolRenderer, QgsFillSymbol, QgsSimpleMarkerSymbolLayer, QgsMarkerSymbol,
                           QgsPointPatternFillSymbolLayer, QgsSimpleLineSymbolLayer, Qgis, QgsMapLayer,
                           QgsGeometry, QgsFeatureRequest, QgsFeature, QgsLineSymbolLayer, QgsLineSymbol)
    from qgis.PyQt.QtCore import QSize, Qt, QPoint, QRect
    from qgis.PyQt.QtGui import QColor, QImage, QPainter
    app = QgsApplication([], False); app.initQgis()
    warnings = []

    # ---- find the ecoregion ----
    eco = QgsVectorLayer(a.shp, 'ecoregion', 'ogr')
    if not eco.isValid():
        print('ERROR: cannot open', a.shp); sys.stdout.flush(); os._exit(2)
    eco.setProviderEncoding('UTF-8')
    feats = []
    for f in eco.getFeatures():
        if (a.id is not None and f['ECO_ID'] == a.id) or (a.name and f['ECO_NAME'] and norm(f['ECO_NAME']) == norm(a.name)):
            feats.append(f)
    if not feats:
        print('ERROR: ecoregion not found:', a.name or a.id); sys.stdout.flush(); os._exit(3)
    f0 = feats[0]
    os.environ.setdefault('V3_ECO_ID', str(int(f0['ECO_ID'])))   # 04:0x boundref override lookup (antarctic_v3 visible-rock region)
    eco_name, eco_id = f0['ECO_NAME'], f0['ECO_ID']
    geom = QgsGeometry.unaryUnion([f.geometry() for f in feats]) if len(feats) > 1 else f0.geometry()
    eco.setSubsetString(f'"ECO_ID" = {int(eco_id)}')
    # ---- 2026-10-17 Antarctic recipe (opt-in, env V3_ANTARCTIC=1; mirrors render_polar_v3.py, see antarctic_v3.py) ----
    ANT = os.environ.get('V3_ANTARCTIC', '0') not in ('', '0', 'off'); ANT_BSET = None; ANT_BS = None
    if ANT and os.environ.get('V3_BOUNDARY_SET'):   # fitted boundaries (same V3_BOUNDARY_SET as the polar renderer): the target is drawn from the set
        sys.path.insert(0, HERE); import antarctic_v3 as _A
        ANT_BS, _bfiles = _A.load_boundary_set(os.environ['V3_BOUNDARY_SET'])
        if int(eco_id) in ANT_BS:
            import shapely as _shp_
            _g84, _s180 = _A.to84_split180(ANT_BS[int(eco_id)]); _q = QgsGeometry(); _q.fromWkb(_shp_.to_wkb(_g84))   # 180-crossing boundaries split at 180 (else exactly to84)
            ANT_BSET = dict(file=os.environ['V3_BOUNDARY_SET'], files=len(_bfiles), ecos_in_set=sorted(ANT_BS), km2_before=None, note='target geometry replaced by the fitted boundary (EPSG:3031 -> 4326)')
            if _s180: ANT_BSET['antimeridian'] = _s180
            geom = _q; feats = feats[:1]
    if int(eco_id) == 0:
        warnings.append("target is 'Rock and Ice' (ECO_ID 0, global, not an ecoregion); Rock and Ice overlay disabled")

    import numpy as np
    from scipy import ndimage as ndi
    from PIL import Image

    # ---- geometry, CRS + bbox (antimeridian aware) ----
    parts = geom.asGeometryCollection() if geom.isMultipart() else [geom]
    def bb(shift):
        xs0, xs1, ys0, ys1 = [], [], [], []
        for p in parts:
            b = p.boundingBox(); x0, x1 = b.xMinimum(), b.xMaximum()
            if shift and x1 < 0: x0, x1 = x0 + 360, x1 + 360
            xs0.append(x0); xs1.append(x1); ys0.append(b.yMinimum()); ys1.append(b.yMaximum())
        return min(xs0), min(ys0), max(xs1), max(ys1)
    b_norm, b_shift = bb(False), bb(True)
    crosses = (b_norm[2] - b_norm[0]) > 180 and (b_shift[2] - b_shift[0]) < (b_norm[2] - b_norm[0]) - 1
    lat0, lat1 = geom.boundingBox().yMinimum(), geom.boundingBox().yMaximum()
    if lat0 < -85 or lat1 > 85:
        warnings.append(f'latitude range {lat0:.1f}..{lat1:.1f} clipped to +/-85 (Web Mercator); polar distortion')
    g_draw = QgsGeometry(geom)
    if crosses:
        sp = []
        for p in parts:
            q = QgsGeometry(p)
            i = 0
            while True:
                v = q.vertexAt(i)
                if v.isEmpty(): break
                if abs(abs(v.x()) - 180) < 1e-4: q.moveVertex(math.copysign(180.0, v.x()), v.y(), i)
                i += 1
            if p.boundingBox().xMaximum() < 0: q.translate(360, 0)
            sp.append(q)
        g_draw = QgsGeometry.unaryUnion(sp)
        warnings.append('antimeridian-crossing ecoregion: seam at 180 deg dissolved; tiles stitched from both sides')
    clip = QgsGeometry.fromRect(QgsRectangle(-180, -85, 540, 85))
    g_bb = g_draw.intersection(clip).densifyByCount(4)
    wgs = QgsCoordinateReferenceSystem('EPSG:4326')
    merc = QgsCoordinateReferenceSystem('EPSG:3857')
    m180 = QgsCoordinateReferenceSystem(); m180.createFromProj(MERC180)
    def to_xy(g, crs):
        g = QgsGeometry(g); g.transform(QgsCoordinateTransform(wgs, crs, QgsProject.instance())); return g
    dst0 = m180 if crosses else merc
    gxy = to_xy(g_bb, dst0)
    bx = gxy.boundingBox()
    pl = sorted(((pp.area(), pp.boundingBox()) for pp in (gxy.asGeometryCollection() if gxy.isMultipart() else [gxy])),
                key=lambda t: -t[0])
    tot = sum(t[0] for t in pl) or 1.0
    core = QgsRectangle(pl[0][1]); acc = pl[0][0]
    for ar, bbp in pl[1:]:
        if acc / tot >= a.core_frac: break
        core.combineExtentWith(bbp); acc += ar
    out_frac = 1 - acc / tot

    tiles = {}
    for nm, lyr, ext in TILE_LAYERS:
        uri = f'tilePixelRatio=1&type=xyz&url={MFF.format(lyr=lyr, ext=ext)}&zmax={ZMAX}&zmin=0'
        rl = QgsRasterLayer(uri, nm, 'wms')
        if not rl.isValid(): warnings.append(f'tile layer {nm} invalid')
        tiles[nm] = rl
    rlay = QgsVectorLayer(a.shp, 'rockice', 'ogr'); rlay.setSubsetString('"ECO_ID" = 0')
    rf = next(rlay.getFeatures(), None) if not os.environ.get('V3_FRAME_ONLY') else None   # 21:2x: V3_FRAME_ONLY dry run skips the global Rock and Ice load
    ri_global = rf.geometry() if rf is not None else None

    def mem_layer(geoms, name, renderer):
        ml = QgsVectorLayer('MultiPolygon?crs=EPSG:4326', name, 'memory')
        fl = []
        for gg in geoms:
            ft = QgsFeature(); ft.setGeometry(gg); fl.append(ft)
        ml.dataProvider().addFeatures(fl); ml.updateExtents(); ml.setRenderer(renderer)
        return ml
    def simple(fill=None, line=None, width=0.0, join='bevel'):
        d = {'color': fill or '0,0,0,0', 'style': 'solid' if fill else 'no',
             'outline_color': line or '0,0,0,0', 'outline_style': 'solid' if line else 'no',
             'outline_width': str(width), 'outline_width_unit': 'Pixel', 'joinstyle': join}
        return QgsSingleSymbolRenderer(QgsFillSymbol.createSimple(d))
    def q2n(qi):
        qi = qi.convertToFormat(QImage.Format_RGBA8888); ptr = qi.constBits(); ptr.setsize(qi.sizeInBytes())
        return np.frombuffer(ptr, np.uint8).reshape(qi.height(), qi.bytesPerLine())[:, :qi.width() * 4].reshape(qi.height(), qi.width(), 4).copy()
    def n2q(arr):
        h, w = arr.shape[:2]; arr = np.ascontiguousarray(arr)
        return QImage(arr.data, w, h, 4 * w, QImage.Format_RGBA8888).copy()
    def remove_cities(qi):
        """Urban areas and capital markers live only in the maps-for-free Admin GIF layer: palette red (230,0,0)
        with a 1-px (17,17,17) outline. Borders (200/204/220 grey) and coastlines (37,37,37) use other entries. Make the
        red, the near-black outline pixels within 4 px of red and outline pixels 8-connected to those, transparent; the relief underneath is intact
        (it has no city layer), so nothing has to be inpainted. Runs on the tile-resolution image before downsampling."""
        ar = q2n(qi); rgb = ar[:, :, :3].astype(np.int16); al = ar[:, :, 3]
        red = (al > 0) & (rgb[:, :, 0] >= 150) & (rgb[:, :, 1] <= 90) & (rgb[:, :, 2] <= 90) & (rgb[:, :, 0] - rgb[:, :, 1] >= 120)
        if not red.any(): return qi, dict(red_px=0, outline_px=0)
        dark = (al > 0) & (rgb.max(2) <= 27)
        outl = dark & ndi.binary_dilation(red, iterations=4)
        # outline-only spurs (thin city arms drawn without red fill) extend further: grow through connected outline pixels
        outl = ndi.binary_propagation(outl, structure=np.ones((3, 3), bool), mask=dark)
        kill = red | outl
        ar[kill] = 0
        return n2q(ar), dict(red_px=int(red.sum()), outline_px=int(outl.sum()), dark_px_kept=int((dark & ~outl).sum()))

    def fill_gaps(qi):
        """QGIS occasionally leaves a 1-px transparent column/row at a tile boundary in large renders; fill 1-2 px
        transparent runs that have content on both sides (works for opaque relief and for water/admin overlays)"""
        arr = q2n(qi).astype(np.int32); A = arr[:, :, 3]; filled = 0
        for gap in (1, 2):
            for ax in (0, 1):
                prev = np.roll(arr, gap, axis=ax); nxt = np.roll(arr, -1, axis=ax)
                if gap == 2: nxt = np.roll(arr, -1, axis=ax); prev = np.roll(arr, 1, axis=ax); nxt2 = np.roll(arr, -2, axis=ax); prev2 = np.roll(arr, 2, axis=ax)
                hole = arr[:, :, 3] == 0
                if gap == 1:
                    m = hole & (prev[:, :, 3] > 0) & (nxt[:, :, 3] > 0)
                    src = (prev + nxt) // 2
                else:
                    m = hole & (((prev[:, :, 3] > 0) & (nxt2[:, :, 3] > 0) & (nxt[:, :, 3] == 0)) |
                                ((nxt[:, :, 3] > 0) & (prev2[:, :, 3] > 0) & (prev[:, :, 3] == 0)))
                    src = np.where(((prev[:, :, 3] > 0))[:, :, None], prev, nxt)
                # do not fill along the image border (roll wraps around)
                if ax == 1: m[:, :gap] = False; m[:, -gap:] = False
                else: m[:gap, :] = False; m[-gap:, :] = False
                if m.any():
                    arr[m] = src[m]; filled += int(m.sum())
        return n2q(arr.astype(np.uint8)), filled
    def downsample(qi, w, h):
        """premultiplied Lanczos downsample (no colour fringes at transparent edges)"""
        if qi.width() == w and qi.height() == h: return qi
        im = Image.fromarray(q2n(qi), 'RGBA').convert('RGBa').resize((w, h), Image.LANCZOS).convert('RGBA')
        return n2q(np.asarray(im))
    render_ms = [0]
    def render(layers, crs, r, w, h, transparent, warn):
        ms = QgsMapSettings(); ms.setLayers(layers); ms.setDestinationCrs(crs)
        ms.setOutputSize(QSize(w, h)); ms.setOutputDpi(a.dpi)
        ms.setBackgroundColor(QColor(0, 0, 0, 0) if transparent else QColor(255, 255, 255))
        ms.setOutputImageFormat(QImage.Format_ARGB32_Premultiplied)
        ms.setExtent(r); ms.setFlag(QgsMapSettings.Antialiasing, True)
        ms.setTransformContext(QgsProject.instance().transformContext())
        job = QgsMapRendererParallelJob(ms); job.start(); job.waitForFinished()
        for err in job.errors(): warn.append(f'render error [{err.layer}]: {err.message}')
        render_ms[0] += job.renderingTime()
        return job.renderedImage(), ms

    def render_variant(kind):
        warns = list(warnings)
        W, H = W0, H0
        m_t = a.margin if kind == 'main' else a.margin_zoom
        framing = dict(n_parts=len(pl), core_area_frac=round(acc / tot, 4), margin_target=m_t)
        dst = dst0
        frame_box = bx
        force_z = a.zoom if kind == 'main' else a.zoom_zoom
        if (a.extent and kind == 'main') or (a.extent_zoom and kind == 'zoom'):
            e = list(map(float, (a.extent if kind == 'main' else a.extent_zoom).split(',')))
            rect0 = QgsRectangle(*e); res = rect0.width() / W; z = math.log2(RES0 / res)
            framing['rule'] = 'explicit extent'
            cx, cy = rect0.center().x(), rect0.center().y()
        else:
            res_of = lambda b, m: max(b.width() * m / W, b.height() * m / H)
            r_core, r_all = res_of(core, m_t), res_of(bx, FIT_MIN)
            res = max(r_core, r_all)
            if out_frac == 0 or (core.width() >= bx.width() - 1 and core.height() >= bx.height() - 1):
                framing['rule'] = f'margin {m_t} on full bbox'
                res = res_of(bx, m_t)
            elif r_all <= r_core:
                framing['rule'] = f'margin {m_t} on main mass ({acc / tot:.1%} of area); all {len(pl)} parts in frame'
            elif out_frac <= 0.02 and r_all > r_core * OUTLIER_ZOOMOUT:
                res = r_core; frame_box = core
                framing['rule'] = f'margin {m_t} on main mass; outlying parts ({out_frac:.1%} of area) left out'
                warns.append(f'framing on the main mass: outlying parts with {out_frac:.1%} of the area are outside the frame')
            elif kind == 'zoom' and a.variant == 'both' and res_of(core, a.margin) < r_all:
                # main map already has to zoom out to show every part -> a fit-all Zoom would be identical; Zoom shows the main mass instead
                res = r_core; frame_box = core
                framing['rule'] = f'margin {m_t} on main mass; outlying parts ({out_frac:.1%} of area) left out (main map shows all {len(pl)} parts)'
                warns.append(f'Zoom framed on the main mass: the main map already has to zoom out to fit all {len(pl)} parts, so a fit-all Zoom would be identical')
            else:
                framing['rule'] = f'zoomed out from margin {m_t} on main mass to keep all {len(pl)} parts in frame (min margin {FIT_MIN})'
            z = math.log2(RES0 / res)
            if force_z is not None: z = float(force_z); framing['rule'] += f'; zoom forced to {z}'
            if a.integer_zoom: z = float(round(z)); framing['rule'] += '; integer zoom (--integer-zoom)'
            if z > ZMAX:
                warns.append(f'scale capped at z{ZMAX} (deepest maps-for-free tiles; no upsampling): margin larger than {m_t}')
                framing['capped_at_zmax'] = True; z = float(ZMAX)
                if kind == 'main' and force_z is None and a.variant == 'both':
                    # the Zoom (tighter margin) is capped too: keep the pair distinct by framing the main one normal step wider
                    z = round(ZMAX - math.log2(a.margin / a.margin_zoom), 4)
                    framing['rule'] += f'; both capped at z{ZMAX}: main set {math.log2(a.margin / a.margin_zoom):.2f} zoom levels wider than the Zoom'
                    warns.append(f'main framed at z{z:.2f} (one normal main/Zoom step wider than the capped Zoom) so the pair differs')
            if z < ZMIN_F: z = ZMIN_F; warns.append(f'scale limited to z{ZMIN_F:.2f} (world narrower than the frame)')
            res = RES0 / 2 ** z
            if kind == 'main' and a.trim_width and frame_box.width() > 0 and W * res / frame_box.width() > TRIM_TRIGGER:
                W_new = max(H, int(round(frame_box.width() / res * TRIM_MARGIN)))
                if W_new < W:
                    framing['trimmed_width'] = [W, W_new]; warns.append(f'frame width trimmed {W} -> {W_new} px (--trim-width)'); W = W_new
            cx, cy = core.center().x(), core.center().y()
        # ---- fractional scale: tiles at the next deeper integer zoom, downsampled (never upsampled) ----
        zt = min(ZMAX, math.ceil(z - 1e-9) + int(os.environ.get('V3_TILE_Z_PLUS', '0')))   # strip mode: the half-size whole-map pass keeps the full map's tile zoom
        res_t = RES0 / 2 ** zt
        Ws = max(W, int(round(W * res / res_t)))
        if a.allow_upsample > 1 and framing.get('rule') == 'explicit extent' and kind == 'zoom' and res < res_t:
            up = min(a.allow_upsample, res_t / res)
            Ws = int(round(W / up))
            framing['upsampled'] = round(up, 3)
            warns.append(f'EXCEPTION: relief tiles upsampled x{up:.2f} beyond z{ZMAX} (--allow-upsample) for a close-up')
        Hs = int(round(H * Ws / W))
        res = Ws * res_t / W; z = math.log2(RES0 / res)
        _SF = os.environ.get('V3_STRIP_FULL') if framing.get('rule') == 'explicit extent' else None; _l = 0
        if _SF:   # 2026-10-18 strip mode: the FULL frame's quantised scale and origin (not this strip's own Ws rounding / bbox padding)
            _f = [float(v) for v in _SF.split(',')]; _FW, _FH = int(_f[4]), int(_f[5]); _r0 = (_f[2] - _f[0]) / _FW
            _WsF = max(_FW, int(round(_FW * _r0 / res_t))); res = _WsF * res_t / _FW; z = math.log2(RES0 / res)
            Ws = max(W, int(round(W * res / res_t))); Hs = int(round(_FH * _WsF / _FW))
            _l = int(round((rect0.xMinimum() - _f[0]) / _r0)); _cxF, _cyF = (_f[0] + _f[2]) / 2, (_f[1] + _f[3]) / 2
            _strip_xmin = _cxF - _FW * res / 2 + _l * res; _strip_ymax = _cyF + _FH * res / 2
            framing['strip'] = dict(offset_px=_l, full=[_FW, _FH], Ws_full=_WsF)
        if frame_box.width() / res > W * 0.97 or frame_box.height() / res > H * 0.97:
            warns.append(f'ecoregion bbox ({frame_box.width()/res:.0f}x{frame_box.height()/res:.0f} px) barely fits / exceeds the {W}x{H} frame')
        fw, fh, pad = W * res, H * res, 0.02 * W * res
        xmin = cx - fw / 2; ymax = cy + fh / 2
        # 21:2x executor: opt-in V3_EXTENT_NOFIT=1 (default OFF -> unchanged): an explicit --extent is NOT moved onto the ecoregion bbox. Needed for a frame given in
        # Web Mercator metres past +180 deg (x > 20037508) for an ecoregion west of 180 (124: published v2 main 175.54E-81.17W): the bbox (x < 0) sits a world away,
        # so the fit step dragged the frame to 157.9W-54.6W. With the flag the frame keeps its centre; the antimeridian wrap below puts it on the lon_0=180 grid.
        _nofit = framing.get('rule') == 'explicit extent' and os.environ.get('V3_EXTENT_NOFIT', '0') not in ('', '0', 'off')
        if _nofit: framing['nofit'] = True
        if frame_box.width() + 2 * pad <= fw and not _nofit:
            xmin = min(max(xmin, frame_box.xMaximum() + pad - fw), frame_box.xMinimum() - pad)
        if frame_box.height() + 2 * pad <= fh and not _nofit:
            ymax = max(min(ymax, frame_box.yMinimum() - pad + fh), frame_box.yMaximum() + pad)
        ymax = min(ymax, O)
        _clampA = ANT and crosses and framing.get('rule') != 'explicit extent'   # 2026-10-17: Antarctic 180-crossing ecoregion (dst0 = Mercator lon_0=180), auto frame only
        if _clampA:   # keep the frame inside the Mercator limit (no tiles south of -85.05 deg) and inside one world of the lon_0=180 grid (the shifted space is cut at lon 0)
            if ymax - fh < -O: ymax = -O + fh; framing['clamped_south'] = 'frame bottom moved up to the Web Mercator limit (-85.05 deg)'
            if fw > 2 * O - 2 * res_t: warns.append('V3_ANTARCTIC: frame wider than one world on the lon_0=180 grid')
            _x0 = min(max(xmin, -O + res_t), O - res_t - fw)
            if abs(_x0 - xmin) > 1: framing['clamped_x'] = f'frame shifted {(_x0 - xmin) / 1000:.0f} km to stay inside lon 0..360 (cut of the shifted space at lon 0)'
            xmin = _x0
        xmin = -O + round((xmin + O) / res_t) * res_t     # snap to the tile pixel grid of zt
        ymax = O - round((O - ymax) / res_t) * res_t
        if _SF:   # strip mode: snap the FULL frame origin to the tile grid (as the full render does), then offset by whole output px (no per-strip re-snap)
            xmin = -O + round((_strip_xmin - _l * res + O) / res_t) * res_t + _l * res; ymax = O - round((O - _strip_ymax) / res_t) * res_t
        if _clampA:
            while ymax - H * res < -O - 1: ymax += res_t
            while xmin + W * res > O: xmin -= res_t
            while xmin < -O: xmin += res_t
        rect = QgsRectangle(xmin, ymax - H * res, xmin + W * res, ymax)
        rect_s = QgsRectangle(xmin, ymax - Hs * res_t, xmin + Ws * res_t, ymax)
        bw, bh = frame_box.width(), frame_box.height()
        eff_margin = min(W * res / bw, H * res / bh) if bw and bh else None
        if dst == merc and (rect.xMinimum() < -O - 1 or rect.xMaximum() > O + 1):
            sh = O if rect.xMinimum() < -O else -O
            rect = QgsRectangle(rect.xMinimum() + sh, rect.yMinimum(), rect.xMaximum() + sh, rect.yMaximum())
            rect_s = QgsRectangle(rect_s.xMinimum() + sh, rect_s.yMinimum(), rect_s.xMaximum() + sh, rect_s.yMaximum())
            dst = m180
            warns.append('frame crosses the antimeridian: tiles stitched from both sides')
        inv_lat = lambda yy: math.degrees(2 * math.atan(math.exp(yy / R_EARTH)) - math.pi / 2)
        wrap = lambda d: (d + 180) % 360 - 180
        if dst == merc:
            win = [(rect.xMinimum() / O * 180, inv_lat(rect.yMinimum()), rect.xMaximum() / O * 180, inv_lat(rect.yMaximum()), 0)]
        else:
            lw_, le_ = wrap(rect.xMinimum() / O * 180 + 180), wrap(rect.xMaximum() / O * 180 + 180)
            win = [(lw_, inv_lat(rect.yMinimum()), 180, inv_lat(rect.yMaximum()), 0),
                   (-180, inv_lat(rect.yMinimum()), le_, inv_lat(rect.yMaximum()), 360)]
        if os.environ.get('V3_FRAME_ONLY'):   # 21:2x opt-in dry run: print the final frame and stop before any tile / vector rendering
            _lo0 = rect.xMinimum() / O * 180 + (180 if dst != merc else 0); _lo1 = rect.xMaximum() / O * 180 + (180 if dst != merc else 0)
            print('FRAME_ONLY', json.dumps(dict(kind=kind, dst='EPSG:3857' if dst == merc else 'Mercator lon_0=180', extent=[rect.xMinimum(), rect.yMinimum(), rect.xMaximum(), rect.yMaximum()],
                  extent_lonlat=[wrap(_lo0), inv_lat(rect.yMinimum()), wrap(_lo1), inv_lat(rect.yMaximum())], size=[W, H], zoom=round(z, 4), tile_zoom=zt, framing=framing, warns=warns)), flush=True)
            os._exit(0)

        # ---- Rock and Ice clipped to the frame ----
        ri_geoms, ri_info = [], dict(mode=a.rockice, shown=False)
        adj, adj_draw = [], []
        if a.rockice != 'off' and int(eco_id) != 0 and ri_global is not None:
            for (x0, y0, x1, y1, sh) in win:
                c = ri_global.clipped(QgsRectangle(x0 - 0.5, max(y0 - 0.5, -89.9), x1 + 0.5, min(y1 + 0.5, 89.9)))
                if c is None or c.isEmpty(): continue
                for prt in (c.asGeometryCollection() if c.isMultipart() else [c]):
                    if prt.isEmpty() or prt.area() <= 0: continue
                    if sh: prt.translate(sh, 0)
                    ri_geoms.append(prt)
            tb = g_draw.boundingBox(); tb.grow(0.05)
            eng = QgsGeometry.createGeometryEngine(g_draw.constGet()); eng.prepareGeometry()
            for rp in ri_geoms:
                cands = [rp]
                if rp.boundingBox().xMaximum() > 180:
                    q = QgsGeometry(rp); q.translate(-360, 0); cands.append(q)
                for cg in cands:
                    if not cg.boundingBox().intersects(tb): continue
                    rb = cg.buffer(0.01, 4)
                    if eng.intersects(rb.constGet()): adj.append(cg); adj_draw.append(rp); break
            ri_info.update(parts_in_frame=len(ri_geoms), parts_touching_target=len(adj))
            show = a.rockice == 'on' or (a.rockice == 'auto' and len(adj) > 0)
            ri_info['shown'] = bool(show and ri_geoms)
            if not ri_info['shown']: ri_geoms = []
        hole_mode = a.hole_outline
        if hole_mode == 'auto' and not adj: hole_mode = 'all'
        g_line, dropped, kept = g_draw, 0, 0
        tiny_holes = 0
        if True:   # v3: always walk the rings (tiny-hole rule applies in every mode)
            polys = g_draw.asMultiPolygon() if g_draw.isMultipart() else [g_draw.asPolygon()]
            ri_union = QgsGeometry.unaryUnion(adj) if (hole_mode == 'auto' and adj) else None
            newp = []
            for pg in polys:
                if not pg: continue
                keep = [pg[0]]
                for hr in pg[1:]:
                    drop = hole_mode == 'exterior'
                    if not drop and a.min_hole_px > 0:
                        hp0 = QgsGeometry.fromPolygonXY([hr]); hb = hp0.boundingBox()
                        clat = math.cos(math.radians(max(-85.0, min(85.0, hb.center().y()))))
                        dpx = math.sqrt(max(hp0.area(), 0) * 111319.49 ** 2 / clat) / res
                        if dpx < a.min_hole_px: drop = True; tiny_holes += 1
                    if not drop and ri_union is not None:
                        hp = QgsGeometry.fromPolygonXY([hr])
                        if hp.area() > 0 and ri_union.boundingBox().intersects(hp.boundingBox()):
                            drop = ri_union.intersection(hp).area() / hp.area() > 0.5
                    if drop: dropped += 1
                    else: keep.append(hr); kept += 1
                newp.append(keep)
            g_line = QgsGeometry.fromMultiPolygonXY(newp)
        merged = None
        if a.merge_px > 0:
            latc = (g_line.boundingBox().yMinimum() + g_line.boundingBox().yMaximum()) / 2
            dd = a.merge_px * res * math.cos(math.radians(max(-85.0, min(85.0, latc)))) / 111319.49
            n0 = g_line.constGet().numGeometries() if g_line.isMultipart() else 1
            g_line = g_line.simplify(dd / 12).buffer(dd, 2).buffer(-dd, 2).simplify(dd / 12)   # simplify to ~0.5 px first: memory
            n1 = g_line.constGet().numGeometries() if g_line.isMultipart() else 1
            merged = dict(merge_px=a.merge_px, parts_before=n0, parts_after=n1)
            warns.append(f'outline: parts closer than ~{2 * a.merge_px:g} px merged ({n0} -> {n1} parts; --merge-px {a.merge_px:g})')
        ri_info.update(hole_outline=hole_mode, holes_outlined=kept, holes_without_outline=dropped, tiny_holes_no_ring=tiny_holes, min_hole_px=a.min_hole_px)
        if tiny_holes: warns.append(f'{tiny_holes} tiny holes (< {a.min_hole_px:g} px across) drawn without a ring')

        # ---- tiles (rendered at zt, 1 px = 1 tile px, then downsampled to the frame) ----
        def render_tiles(layers, transparent):
            if dst == merc:
                return render(layers, merc, rect_s, Ws, Hs, transparent, warns)[0]
            out = QImage(Ws, Hs, QImage.Format_ARGB32_Premultiplied); out.fill(QColor(0, 0, 0, 0))
            pa = QPainter(out)
            wa = int(round(max(0, min(Ws, -rect_s.xMinimum() / res_t))))
            P = 4
            if wa > 0:
                ra = QgsRectangle(rect_s.xMinimum() + O, rect_s.yMinimum(), rect_s.xMinimum() + O + (wa + P) * res_t, rect_s.yMaximum())
                pa.drawImage(QPoint(0, 0), render(layers, merc, ra, wa + P, Hs, transparent, warns)[0], QRect(0, 0, wa, Hs))
            if wa < Ws:
                x0 = rect_s.xMinimum() + wa * res_t - O
                rb = QgsRectangle(x0 - P * res_t, rect_s.yMinimum(), x0 + (Ws - wa) * res_t, rect_s.yMaximum())
                pa.drawImage(QPoint(wa, 0), render(layers, merc, rb, Ws - wa + P, Hs, transparent, warns)[0], QRect(P, 0, Ws - wa, Hs))
            pa.end()
            return out
        water = render_tiles([tiles['Water']], True)
        water_fix = None
        if not a.no_water_fix and zt in (7, 8):
            fz = 6 if zt == 7 else 9
            fl = QgsRasterLayer(f'tilePixelRatio=1&type=xyz&url={MFF.format(lyr="water", ext="gif")}&zmax={fz}&zmin={fz}',
                                'water_fb', 'wms')
            fb = render_tiles([fl], True)
            wp, wf = q2n(water), q2n(fb)
            fill = (wf[:, :, 3] > 0) & (np.abs(wf[:, :, :3].astype(int) - [160, 190, 240]).max(2) <= 12)
            big = ndi.binary_opening(fill, iterations=3)
            lab, n = ndi.label(big)
            if n:
                sizes = ndi.sum(big, lab, range(1, n + 1))
                big = np.isin(lab, np.where(sizes >= 400)[0] + 1)
                prim_has = ndi.binary_dilation(wp[:, :, 3] > 0, iterations=2)
                lab2, n2 = ndi.label(big)
                add = np.zeros_like(big)
                for k in range(1, n2 + 1):
                    comp = lab2 == k
                    if (prim_has & comp).sum() / comp.sum() < 0.2: add |= comp
                add = ndi.binary_dilation(add, iterations=3) & (wf[:, :, 3] > 0) & (wp[:, :, 3] == 0)
                if add.any():
                    wp[add] = wf[add]; water = n2q(wp)
                    water_fix = dict(fallback_zoom=fz, px_filled_at_tile_zoom=int(add.sum()))
                    warns.append(f'water: {int(add.sum())} px of lakes missing from z{zt} tiles filled from z{fz}')
        # ---- Aral Sea: maps-for-free water tiles mix three shorelines (z4-6/z9 pre-1960 full lake, z10 ~1990s, z7/z8 cut at a
        # tile column -> rectangular half-lake). Inside the historic basin the tile water is replaced, at every zoom, by Natural
        # Earth 10m v5 lakes (public domain, modern North/South Aral), drawn in the tiles' own water fill and shoreline colours.
        water_streaks = None
        if a.fix_water_streaks:   # 2026-10-17: water-tile artefact lines (straight, horizontal, water fill on both sides) -> fill colour
            wq_ = q2n(water).copy(); al_ = wq_[:, :, 3] > 0; R_, G_, B_ = [wq_[:, :, i].astype(int) for i in range(3)]
            fillc = al_ & (np.abs(R_ - 160) <= 10) & (np.abs(G_ - 190) <= 10) & (np.abs(B_ - 240) <= 10)
            dark = al_ & (R_ < 150) & (B_ > R_ + 40)
            runs = []; MINRUN = int(round(60 * Ws / W)); fixm = np.zeros(al_.shape, bool)
            for y_ in range(4, al_.shape[0] - 4):
                row = dark[y_]
                if row.sum() < MINRUN: continue
                lab_, n_ = ndi.label(row)
                for k_, sl_ in enumerate(ndi.find_objects(lab_), 1):
                    xa_, xb_ = sl_[0].start, sl_[0].stop
                    if xb_ - xa_ < MINRUN: continue
                    up_, dn_ = fillc[y_ - 3, xa_:xb_].mean(), fillc[y_ + 3, xa_:xb_].mean()
                    if up_ >= 0.95 and dn_ >= 0.95:
                        band = slice(y_ - 2, y_ + 3)
                        m_ = np.zeros(al_.shape, bool); m_[band, xa_:xb_] = al_[band, xa_:xb_] & ~fillc[band, xa_:xb_]
                        fixm |= m_; runs.append([int(xa_ * W / Ws), int(y_ * H / Hs), int(xb_ * W / Ws), int(y_ * H / Hs)])
            if fixm.any():
                wq_[fixm, :3] = (160, 190, 240); wq_[fixm, 3] = 255; water = n2q(wq_)
            water_streaks = dict(rule='WATER-tile straight horizontal shoreline-coloured runs (>= 60 output px) with lake/sea fill 3 px above and below over >= 95% of the run -> fill colour #A0BEF0',
                                 removed=len(runs), px=int(fixm.sum()), runs_px=runs[:20])
            if runs: warns.append(f'water-tile streaks: {len(runs)} run(s) replaced by water fill')
        aral_fix = None; aral_mask = None
        if not a.no_aral_fix and dst == merc:
            ab = ARAL['bbox_merc']
            if rect_s.intersects(QgsRectangle(*ab)):
                bm = q2n(render_tiles([mem_layer([QgsGeometry.fromWkt(ARAL['basin_wkt'])], 'aral_basin', simple(fill='0,0,0,255'))], True))[:, :, 3] > 0
                lk = q2n(render_tiles([mem_layer([QgsGeometry.fromWkt(x['wkt']) for x in ARAL['lakes']], 'aral_ne10m',
                                                 simple(fill='160,190,240,255', line='0,0,127,255', width=1.0, join='round'))], True))
                wp = q2n(water)
                erased = int(((wp[:, :, 3] > 0) & bm).sum())
                wp[bm] = 0
                al = lk[:, :, 3:4].astype(np.float32) / 255
                wp[:, :, :3] = (lk[:, :, :3] * al + wp[:, :, :3] * (1 - al)).astype(np.uint8)
                wp[:, :, 3] = np.maximum(wp[:, :, 3], lk[:, :, 3])
                water = n2q(wp); aral_mask = bm
                aral_fix = dict(source='Natural Earth 10m lakes v5.0.0', tile_water_px_erased=erased, ne_px_drawn=int((lk[:, :, 3] > 0).sum()))
                warns.append(f'Aral Sea: tile water replaced by Natural Earth 10m lakes ({erased} tile px erased in the basin)')
        below_s, g1 = fill_gaps(render_tiles([tiles['Ice'], tiles['Relief']], True))
        water, g2 = fill_gaps(water)
        admin_s, g3 = fill_gaps(render_tiles([tiles['Admin']], True))
        cities = None
        if not a.keep_cities:
            admin_s, cities = remove_cities(admin_s)
            if cities['red_px']: warns.append(f"cities: {cities['red_px']} red + {cities['outline_px']} outline px removed from the Admin layer (z{zt})")
        if aral_mask is not None:   # the Admin layer also traces the pre-1960 Aral shoreline/islands (dark coast lines): drop them in the basin
            ad = q2n(admin_s); dk = (ad[:, :, 3] > 0) & (ad[:, :, :3].max(2) <= 70) & aral_mask
            ad[dk] = 0; admin_s = n2q(ad); aral_fix['admin_coast_px_removed'] = int(dk.sum())
            # the Admin tiles' Kazakhstan-Uzbekistan border (solid (220,220,220), ~2.5 tile px, no dash) stops at the pre-1960
            # shoreline (plus an island stub). Mask the tile border inside the basin and draw the Natural Earth 10m v5 line there.
            if not a.no_aral_border and ARAL.get('border'):
                rgb = ad[:, :, :3].astype(np.int16)
                bz = q2n(render_tiles([mem_layer([QgsGeometry.fromWkt(ARAL['border']['zone_wkt'])], 'aral_bzone', simple(fill='0,0,0,255'))], True))[:, :, 3] > 0
                grey = (ad[:, :, 3] > 0) & (rgb.min(2) >= 180) & (rgb.max(2) - rgb.min(2) <= 12)
                # stub pieces inside the basin plus tile border connected to them (gaps <= 3 px) within the basin+0.25 deg zone
                lt = ndi.binary_propagation(grey & aral_mask, structure=np.ones((7, 7), bool), mask=grey & bz)
                rest = grey & ~lt
                # the NE line is trimmed 0.06 deg short of the zone edge; bridge each outer end to the nearest tile border pixel
                # left outside the zone so the join has no lateral step
                X0, Y1 = rect_s.xMinimum(), rect_s.yMaximum(); sx = rect_s.width() / Ws; sy = rect_s.height() / Hs
                bfeats = [QgsGeometry.fromWkt(ARAL['border']['wkt_trimmed'])]; bridges = 0
                for lon, lat in ARAL['border']['outer_ends']:
                    mx = math.radians(lon) * 6378137.0; my = 6378137.0 * math.log(math.tan(math.pi / 4 + math.radians(lat) / 2))
                    px, py = (mx - X0) / sx, (Y1 - my) / sy
                    if not (0 <= px < Ws and 0 <= py < Hs): continue
                    r = 40; y0_, x0_ = max(0, int(py) - r), max(0, int(px) - r)
                    cand = np.argwhere(rest[y0_:int(py) + r, x0_:int(px) + r] & ~bz[y0_:int(py) + r, x0_:int(px) + r])
                    if not len(cand): continue
                    d2 = (cand[:, 0] + y0_ - py) ** 2 + (cand[:, 1] + x0_ - px) ** 2; d2 = np.where(d2 < 144, d2 + 1e9, d2)   # >= 12 px: gentle taper
                    k = d2.argmin(); ty, tx = cand[k] + (y0_, x0_)
                    tmx, tmy = X0 + (tx + 0.5) * sx, Y1 - (ty + 0.5) * sy
                    tlon = math.degrees(tmx / 6378137.0); tlat = math.degrees(2 * math.atan(math.exp(tmy / 6378137.0)) - math.pi / 2)
                    bfeats.append(QgsGeometry.fromWkt(f'LINESTRING ({lon} {lat}, {tlon} {tlat})')); bridges += 1
                bl = QgsVectorLayer('MultiLineString?crs=EPSG:4326', 'aral_border', 'memory'); fl = []
                for gg in bfeats:
                    ft = QgsFeature(); ft.setGeometry(gg); fl.append(ft)
                bl.dataProvider().addFeatures(fl); bl.updateExtents()
                bl.setRenderer(QgsSingleSymbolRenderer(QgsLineSymbol.createSimple({'line_color': '220,220,220,255', 'line_width': str(a.aral_border_width),
                              'line_width_unit': 'Pixel', 'line_style': 'solid', 'capstyle': 'round', 'joinstyle': 'round'})))
                bd = q2n(render_tiles([bl], True)); ba = bd[:, :, 3:4].astype(np.float32) / 255
                lt |= grey & bz & ndi.binary_dilation(bd[:, :, 3] > 0, iterations=6)
                ad[lt] = 0
                ad[:, :, :3] = (bd[:, :, :3] * ba + ad[:, :, :3] * (1 - ba)).astype(np.uint8); ad[:, :, 3] = np.maximum(ad[:, :, 3], bd[:, :, 3])
                admin_s = n2q(ad)
                aral_fix['border'] = dict(source=ARAL['border']['source'], tile_border_px_masked=int(lt.sum()), bridges=bridges, ne_px_drawn=int((bd[:, :, 3] > 0).sum()))
        if a.drop_admin_coast:
            adx = q2n(admin_s); rgbx = adx[:, :, :3].astype(np.int16)
            dk_ = (adx[:, :, 3] > 0) & (rgbx.max(2) <= 90) & (rgbx.max(2) - rgbx.min(2) <= 30)
            adx[dk_] = 0; admin_s = n2q(adx)
            warns.append(f'EXCEPTION: Admin-tile coastline dropped ({int(dk_.sum())} px; misregistered against the relief) (--drop-admin-coast)')
        if g1: warns.append(f'filled {g1} px of tile-boundary gaps in the relief render')
        ad3 = q2n(admin_s); rgb3 = ad3[:, :, :3].astype(np.int16)
        grey3 = (ad3[:, :, 3] > 0) & (rgb3.min(2) >= 150) & (rgb3.max(2) - rgb3.min(2) <= 16)
        sea_borders = None
        if not a.keep_sea_borders and (dst == merc or dst == m180) and grey3.any():
            # v3: maritime/EEZ lines in the Admin tiles cross open sea; drop border pixels far from Natural Earth 10m land
            # (land incl. islands; px within --sea-border-px of land are kept so land borders still reach the coast)
            from osgeo import ogr as _ogr
            _R = 6378137.0
            _off = 180.0 if dst == m180 else 0.0   # Mercator lon_0=180 frames (antimeridian): x is measured from 180 deg
            _wrap = lambda L: (L + 180.0) % 360.0 - 180.0
            lo0, lo1 = math.degrees(rect_s.xMinimum() / _R) + _off, math.degrees(rect_s.xMaximum() / _R) + _off
            la0 = math.degrees(2 * math.atan(math.exp(rect_s.yMinimum() / _R)) - math.pi / 2); la1 = math.degrees(2 * math.atan(math.exp(rect_s.yMaximum() / _R)) - math.pi / 2)
            # OPEN OCEAN mask: Natural Earth 10m ocean v5.1.1, world-ocean part only (the detached Caspian part dropped; lakes such as
            # Aral, Victoria, Tanganyika are not ocean in NE). Lines over inland seas/lakes are therefore never removed.
            global _OCEAN
            if '_OCEAN' not in globals():
                import shapely as _sh
                _OCEAN = _sh.from_wkb(open(os.path.join(os.environ.get('ECOREGIONS_DATA', os.path.join(HERE, 'data')), 'ne_10m_open_ocean_5.1.1.wkb'), 'rb').read())
            import shapely as _sh
            _ya, _yb = max(la0 - 1, -85), min(la1 + 1, 85)
            if lo1 + 1 > 180 or lo0 - 1 < -180:   # frame spans the 180 deg meridian: clip both sides (proj wraps them into the lon_0=180 grid)
                _w0, _w1 = _wrap(lo0 - 1), _wrap(lo1 + 1)
                _parts = [_sh.clip_by_rect(_OCEAN, _w0, _ya, 180, _yb), _sh.clip_by_rect(_OCEAN, -180, _ya, _w1, _yb)]
            else:
                _parts = [_sh.clip_by_rect(_OCEAN, lo0 - 1, _ya, lo1 + 1, _yb)]
            lg = [QgsGeometry.fromWkt(_p.wkt) for _oc in _parts for _p in getattr(_oc, 'geoms', [_oc]) if not _p.is_empty]
            if lg:
                lm = ~(q2n(render_tiles([mem_layer(lg, 'ne_open_ocean', simple(fill='0,0,0,255'))], True))[:, :, 3] > 0)   # lm = NOT open ocean
                near = ndi.distance_transform_edt(~lm) <= a.sea_border_px * (Ws / W)
                lab_b, nb = ndi.label(ndi.binary_dilation(grey3, iterations=3), structure=np.ones((3, 3), bool))
                removals = []; drop = np.zeros_like(grey3)
                if nb:
                    touch = ndi.maximum(near & grey3, lab_b, range(1, nb + 1))
                    for k in np.where(~np.asarray(touch, bool))[0] + 1:
                        comp = (lab_b == k) & grey3
                        if not comp.any(): continue
                        ys, xs = np.nonzero(comp); drop |= comp
                        def _ll(px_, py_):
                            mx_ = rect_s.xMinimum() + (px_ + 0.5) * rect_s.width() / Ws; my_ = rect_s.yMaximum() - (py_ + 0.5) * rect_s.height() / Hs
                            return round(_wrap(math.degrees(mx_ / _R) + _off), 3), round(math.degrees(2 * math.atan(math.exp(my_ / _R)) - math.pi / 2), 3)
                        lo_a, la_a = _ll(xs.min(), ys.max()); lo_b, la_b = _ll(xs.max(), ys.min())
                        removals.append(dict(px=int(comp.sum()), bbox_lonlat=[lo_a, la_a, lo_b, la_b],
                                             bbox_px=[int(xs.min() * W / Ws), int(ys.min() * H / Hs), int(xs.max() * W / Ws), int(ys.max() * H / Hs)]))
                ad3[drop] = 0; grey3 &= ~drop
                sea_borders = dict(rule=f'Admin-tile boundary segments lying entirely in NE 10m OPEN OCEAN and > {a.sea_border_px} px from any non-ocean (land, islands, inland seas/lakes) removed; all others kept',
                                   segments_removed=len(removals), px_removed=int(drop.sum()), removals=removals)
                for r_ in removals: warns.append(f"sea border removed: {r_['px']} px, lon/lat bbox {r_['bbox_lonlat']}")
                if a.fix_sea_streaks:
                    # relief-tile artefact: maps-for-free relief jpg has dashed pale lines in open sea (e.g. z10 near 141.9E 2.0S); not an Admin line
                    bq = q2n(below_s).copy(); Lb = bq[:, :, :3].astype(np.float32).mean(2); sc_ = Ws / W
                    vh = int(round(9 * sc_)) | 1
                    med = ndi.median_filter(Lb, size=(vh, 1))
                    far = ndi.distance_transform_edt(~lm) > 20 * sc_
                    cand = ((Lb - med) > 12) & far
                    lab_s, ns_ = ndi.label(ndi.binary_closing(cand, structure=np.ones((1, int(6 * sc_) | 1), bool)))
                    fix = np.zeros_like(cand); streaks = []
                    for k_, sl_ in enumerate(ndi.find_objects(lab_s)):
                        hh_, ww_ = sl_[0].stop - sl_[0].start, sl_[1].stop - sl_[1].start
                        edge_ = sl_[1].start <= 6 * sc_ or sl_[1].stop >= Ws - 6 * sc_   # streak cut by the frame edge: shorter stub allowed
                        if hh_ <= 4 * sc_ and ((ww_ >= 25 * sc_ and ww_ >= 8 * hh_) or (edge_ and ww_ >= 4 * sc_ and ww_ >= 2 * hh_)):
                            fix[sl_] |= (lab_s[sl_] == k_ + 1); streaks.append(dict(bbox_px=[int(sl_[1].start / sc_), int(sl_[0].start / sc_), int(sl_[1].stop / sc_), int(sl_[0].stop / sc_)]))
                    if streaks:   # replace each streak band (bbox + margin) by linear interpolation between the clean rows above and below
                        mg = int(math.ceil(3 * sc_)); fix = np.zeros_like(cand)
                        for st_ in streaks:
                            x0_, y0_, x1_, y1_ = [int(round(v * sc_)) for v in st_['bbox_px']]
                            x0_, x1_ = max(0, x0_ - mg), min(Ws, x1_ + mg); ya_, yb_ = max(0, y0_ - mg - 1), min(Hs - 1, y1_ + mg)
                            top = bq[ya_, x0_:x1_, :3].astype(np.float32); bot = bq[yb_, x0_:x1_, :3].astype(np.float32)
                            for yy in range(ya_ + 1, yb_):
                                t_ = (yy - ya_) / (yb_ - ya_); bq[yy, x0_:x1_, :3] = np.clip(top * (1 - t_) + bot * t_, 0, 255).astype(np.uint8)
                            fix[ya_ + 1:yb_, x0_:x1_] = True
                        below_s = n2q(bq)
                    sea_borders['relief_streaks'] = dict(removed=len(streaks), px=int(fix.sum()), streaks=streaks)
                    if streaks: warns.append(f"relief-tile sea streaks removed: {len(streaks)} ({int(fix.sum())} px)")
        relief_shards = None
        if a.fix_relief_shards and (dst == merc or dst == m180):
            # relief-tile artefact (independent of the Admin layer): flat dark-green wedges over open sea. Truth source: AWS Terrarium DEM,
            # which carries the same SRTM flat-0 patch there; real islands (even 1-2 px islets) read > 0 m, never a flat exact 0.
            import shardlib as _shl
            _ox = 20037508.342789244 if dst == m180 else 0.0
            _xa, _xb = rect_s.xMinimum() + _ox, rect_s.xMaximum() + _ox
            if _xa > 20037508.342789244: _xa -= 2 * 20037508.342789244; _xb -= 2 * 20037508.342789244
            _zd = int(min(max(zt, 6), 12))
            bq2 = q2n(below_s).copy(); sc2 = (Ws / W) ** 2
            try:
                dem_s, dinfo = _shl.terrarium_merc(_xa, rect_s.yMinimum(), _xb, rect_s.yMaximum(), Ws, Hs, z=_zd)
                _keep = q2n(render_tiles([mem_layer([geom], 'eco_keep', simple(fill='0,0,0,255'))], True))[:, :, 3] > 0   # never touch the ecoregion's own land
                import shapely as _sh
                if '_OCEAN' not in globals(): globals()['_OCEAN'] = _sh.from_wkb(open(os.path.join(os.environ.get('ECOREGIONS_DATA', os.path.join(HERE, 'data')), 'ne_10m_open_ocean_5.1.1.wkb'), 'rb').read())
                _R2 = 6378137.0; _o2 = 180.0 if dst == m180 else 0.0
                _l0, _l1 = math.degrees(rect_s.xMinimum() / _R2) + _o2, math.degrees(rect_s.xMaximum() / _R2) + _o2
                _b0 = math.degrees(2 * math.atan(math.exp(rect_s.yMinimum() / _R2)) - math.pi / 2); _b1 = math.degrees(2 * math.atan(math.exp(rect_s.yMaximum() / _R2)) - math.pi / 2)
                _wr = lambda L: (L + 180.0) % 360.0 - 180.0
                if _l1 + 1 > 180 or _l0 - 1 < -180: _pp = [_sh.clip_by_rect(_OCEAN, _wr(_l0 - 1), _b0 - 1, 180, _b1 + 1), _sh.clip_by_rect(_OCEAN, -180, _b0 - 1, _wr(_l1 + 1), _b1 + 1)]
                else: _pp = [_sh.clip_by_rect(_OCEAN, _l0 - 1, _b0 - 1, _l1 + 1, _b1 + 1)]
                _lg = [QgsGeometry.fromWkt(_p.wkt) for _oc in _pp for _p in getattr(_oc, 'geoms', [_oc]) if not _p.is_empty]
                _ocean = (q2n(render_tiles([mem_layer(_lg, 'ne_open_ocean2', simple(fill='0,0,0,255'))], True))[:, :, 3] > 0) if _lg else np.zeros((Hs, Ws), bool)
                _allow = ndi.binary_erosion(_ocean, iterations=max(1, int(round(2 * Ws / W))))
                if a.shard_bbox:
                    _q = [float(v) for v in a.shard_bbox.split(',')]
                    _mx = lambda L: math.radians(L - _o2) * _R2; _my = lambda B_: _R2 * math.log(math.tan(math.pi / 4 + math.radians(B_) / 2))
                    _c0 = int(max(0, (_mx(_q[0]) - rect_s.xMinimum()) / rect_s.width() * Ws)); _c1 = int(min(Ws, (_mx(_q[2]) - rect_s.xMinimum()) / rect_s.width() * Ws))
                    _r0 = int(max(0, (rect_s.yMaximum() - _my(_q[3])) / rect_s.height() * Hs)); _r1 = int(min(Hs, (rect_s.yMaximum() - _my(_q[1])) / rect_s.height() * Hs))
                    _bm = np.zeros_like(_allow)
                    if _c1 > _c0 and _r1 > _r0: _bm[_r0:_r1, _c0:_c1] = True
                    _allow &= _bm
                fixm, groups = _shl.find_flat_shards(bq2[:, :, :3], dem_s, a.shard_min_px * sc2, a.shard_max_px * sc2, keep=_keep, allow=_allow)
                for g_ in groups: g_['bbox_px'] = [int(v * W / Ws) for v in g_['bbox_px']]; g_['px'] = int(round(g_['px'] / sc2))
                if fixm.any():
                    bq2[:, :, :3] = _shl.seafill(bq2[:, :, :3], fixm, grow=max(3, int(round(3.5 * Ws / W))), sigma=12 * Ws / W, sea_band=int(round(6 * Ws / W)), dem=dem_s); below_s = n2q(bq2)
                    warns.append(f"relief-tile shards inpainted: {len(groups)} ({int(fixm.sum() / sc2)} px)")
                relief_shards = dict(bbox=a.shard_bbox, rule=f'land-coloured relief px (G>B+5, G>R) in Natural Earth 10m OPEN OCEAN (eroded 2 px), inside the vetted --shard-bbox, on an exact-0 m Terrarium DEM patch, groups of {a.shard_min_px:g}-{a.shard_max_px:g} px, grown 3 px into DEM<5 m and up to 30 px into flat (untextured) DEM<40 m or |DEM|<12 m land colour, never inside the ecoregion polygons; replaced, together with the sea px of their jpg ringing rim (6 px), by the surrounding sea colour (normalised Gaussian of non-land relief px)',
                                     dem=dinfo, removed=len(groups), shards=groups)
            except Exception as ex_:
                relief_shards = dict(error=repr(ex_)); warns.append(f'relief shard check failed: {ex_!r}')
        ad3[grey3, :3] = a.v3_border_grey; ad3[grey3, 3] = int(round(255 * a.v3_border_alpha)); admin_s = n2q(ad3)
        below = downsample(below_s, W, H); water = downsample(water, W, H); admin = downsample(admin_s, W, H)
        if os.environ.get('V3_RELIEF_GLO30'):   # world_v1 v2: relief replaced by the GLO-30 mff-look shade on the exact output grid
            sys.path.insert(0, os.environ.get('ECOREGIONS_MAPS', os.path.dirname(os.path.abspath(__file__)))); import reliefdem as _RD
            _rgb = _RD.make(rect.xMinimum(), rect.yMinimum(), rect.xMaximum(), rect.yMaximum(), W, H)
            if os.environ.get('V3_RELIEF_GLO30_SEA'):   # opt-in (746): keep the maps-for-free relief-tile sea colour where the tile px is sea-blue
                _mb = q2n(below)[:, :, :3].astype(np.int16); _sea = (_mb[:, :, 2] > _mb[:, :, 0] + 25) & (_mb[:, :, 2] >= _mb[:, :, 1])
                _sea = ndi.binary_opening(_sea, iterations=2); _rgb = _rgb.copy(); _rgb[_sea] = _mb[_sea].astype(np.uint8)
                warns.append(f'relief: GLO30_SEA kept maps-for-free sea colour on {int(_sea.sum())} px')
            below = n2q(np.ascontiguousarray(np.dstack([_rgb, np.full(_rgb.shape[:2], 255, np.uint8)])))
            warns.append('relief: GLO-30 shade (reliefdem.py) ' + json.dumps(_RD.INFO))
            if W > Ws * 1.2:   # upsampled z11 line tiles: de-stair (premultiplied Gaussian, then alpha re-sharpened) -> smooth anti-aliased lines
                from scipy import ndimage as _nd
                _sg = 0.8 * W / Ws
                def _smooth(qi, t0=0.12, t1=0.25):
                    ar = q2n(qi).astype(np.float32); al = ar[:, :, 3:4] / 255
                    pm = np.dstack([_nd.gaussian_filter(ar[:, :, k] * al[:, :, 0], _sg) for k in range(3)]); ab = _nd.gaussian_filter(al[:, :, 0], _sg)
                    rgb = pm / np.maximum(ab, 1e-4)[..., None]; an = np.clip((ab - t0) / t1, 0, 1)
                    return n2q(np.dstack([np.clip(rgb, 0, 255), an * 255]).astype(np.uint8))
                water = _smooth(water); admin = _smooth(admin, 0.35, 0.3)
                warns.append(f'v2: water/admin tile lines de-staired (Gaussian sigma {_sg:.2f} px + alpha re-sharpen), upsampled x{W/Ws:.2f} from z11')
        ri_layer = None
        if ri_geoms:
            rc = [int(v) for v in a.rockice_color.split(',')] + [255]
            ri_layer = mem_layer(ri_geoms, 'rock_and_ice', simple(fill=f'{rc[0]},{rc[1]},{rc[2]},{rc[3]}'))
        ri_img = render([ri_layer], dst, rect, W, H, True, warns)[0] if ri_layer else None
        ri_px = int((q2n(ri_img)[:, :, 3] > 128).sum()) if ri_img is not None else 0
        ri_info['visible_px'] = ri_px
        ri_info['visible'] = ri_px >= RI_VISIBLE_PX

        # ---- geometry statistics at frame scale -> outline width + dot rule ----
        solid_fill, ms0 = render([mem_layer([g_draw], 'm', simple(fill='0,0,0,255'))], dst, rect, W, H, True, warns)
        fmask = q2n(solid_fill)[:, :, 3] > 127
        area_px = int(fmask.sum())
        labf, ncomp_all = ndi.label(fmask)
        csz = ndi.sum(fmask, labf, range(1, ncomp_all + 1)) if ncomp_all else np.array([])
        ncomp = int((csz >= SCATTER_MIN_PX).sum())          # parts big enough to be seen as separate shapes
        lw = STYLE['line_width_px']
        line_rule = 'default'
        if ncomp >= SCATTER_PARTS:
            lw = round(lw * SCATTER_LW_FACTOR, 2); line_rule = f'scattered ({ncomp} visible parts): x{SCATTER_LW_FACTOR}'
        if a.emphasis:
            lw = round(STYLE['line_width_px'] * a.emphasis, 2); line_rule = f'speck emphasis x{a.emphasis} (tiny patches)'
            if a.casing_px is None: a.casing_px = 2.5
        if a.weight_step:
            lw = round(lw + 1.1 * a.weight_step, 2); line_rule += f' +{a.weight_step} weight step(s) of 1.1 px'
        if a.line_width is not None:
            lw = a.line_width; line_rule = f'explicit --line-width {a.line_width} px (blueprint)'
        interior = ndi.binary_erosion(fmask, iterations=int(math.ceil(lw))) if area_px else fmask
        int_px = int(interior.sum())
        dist_f = 1.0
        if a.dots == 'off': dots = 'off (--dots off)'
        elif a.dots == 'on': dots = 'on (--dots on)'
        elif int_px < DOTS_MIN_INTERIOR_PX:
            dots = f'dropped: interior inside the outline only {int_px} px (< {DOTS_MIN_INTERIOR_PX})'
        elif area_px and int_px / area_px < DOTS_SPARSE_FRAC:
            dots = f'sparse x{DOTS_SPARSE_FACTOR}: thin/complex shape, interior {int_px / area_px:.0%} of area'; dist_f = DOTS_SPARSE_FACTOR
        else: dots = 'on'
        dots_on = not dots.startswith(('dropped', 'off'))

        # ---- visibility check: CIEDE2000 between candidate colours and the map around the outline ----
        line_m = q2n(render([mem_layer([g_line], 'l', simple(line='0,0,0,255', width=lw))], dst, rect, W, H, True, warns)[0])[:, :, 3] > 60
        wide_m = q2n(render([mem_layer([g_line], 'l', simple(line='0,0,0,255', width=lw + 2 * BAND_PX))], dst, rect, W, H, True, warns)[0])[:, :, 3] > 60
        band = wide_m & ~line_m
        bgq = QImage(W, H, QImage.Format_ARGB32_Premultiplied); bgq.fill(QColor(255, 255, 255))
        pb = QPainter(bgq)
        for li in (below, ri_img, water, admin):
            if li is not None: pb.drawImage(0, 0, li)
        pb.end()
        bg = q2n(bgq)[:, :, :3]
        pix = bg[band]
        if len(pix) > 200000:
            pix = pix[np.random.default_rng(0).choice(len(pix), 200000, replace=False)]
        scores = {}
        if len(pix):
            lab_bg = rgb2lab(pix)
            for cname, crgb in PALETTE.items():
                de = ciede2000(lab_bg, rgb2lab(np.array([crgb]))[0])
                sc = float(np.percentile(de, 10)); med = float(np.median(de))
                pen = 0.0
                if cname == 'white': pen = WHITE_PENALTY + (100.0 if ri_info.get('visible') else 0.0)
                scores[cname] = dict(p10=round(sc, 1), median=round(med, 1), penalty=pen, score=round(sc - pen, 1))
            de_k = ciede2000(lab_bg, rgb2lab(np.array([CASINGS['black']]))[0])
            for cname in V1_FAMILY:
                de = np.maximum(ciede2000(lab_bg, rgb2lab(np.array([ALL_COLORS[cname]]))[0]), de_k)
                scores[cname + '+casing'] = dict(p10=round(float(np.percentile(de, 10)), 1), median=round(float(np.median(de)), 1),
                                                 score=round(float(np.percentile(de, 10)), 1))
        cname, why = yield scores           # phase 2: the colour is decided per ecoregion (main + Zoom together)
        crgb = ALL_COLORS[cname]
        if a.color_hex:
            _h = a.color_hex.lstrip('#'); crgb = tuple(int(_h[i:i + 2], 16) for i in (0, 2, 4)); cname = '#' + _h.upper()
        st = dict(STYLE)
        st['casing'] = CASINGS[a.casing]
        if a.casing_hex:
            _h = a.casing_hex.lstrip('#'); st['casing'] = tuple(int(_h[i:i + 2], 16) for i in (0, 2, 4))
        casing_rule = 'explicit --casing-px' if a.casing_px is not None else (
            f'scattered target: {V1_CASING_PX_SCATTERED} px' if not line_rule.startswith('default') else f'standard {V1_CASING_PX} px')
        st['casing_px'] = a.casing_px if a.casing_px is not None else (V1_CASING_PX_SCATTERED if not line_rule.startswith('default') else V1_CASING_PX)
        st['fill'] = a.fill; st['tint_color'] = tuple(crgb) + (int(round(255 * a.tint_alpha)),)
        st['dash'] = [float(v) for v in a.dash.split(',')] if a.dash else None
        st['line_color'] = tuple(crgb) + (255,)
        st['line_width_px'] = lw
        if cname == 'cyan' and a.legacy_style:
            st['dot_fill'], st['dot_stroke'] = STYLE['dot_fill'], STYLE['dot_stroke']
        elif not a.legacy_style and a.dot_edge == 'auto':   # v1: dots in the line colour, no edge (crisp, not muddy)
            st['dot_fill'] = tuple(crgb) + (255,); st['dot_stroke'] = (0, 0, 0, 0)
        else:
            Lc = rgb2lab(np.array([crgb]))[0][0]
            st['dot_fill'] = tuple(crgb) + (255,)
            st['dot_stroke'] = (30, 30, 30, 255) if Lc > 70 else (255, 255, 255, 255)
            if a.dot_edge == 'dark': st['dot_stroke'] = (20, 20, 20, 255)
            elif a.dot_edge == 'white': st['dot_stroke'] = (255, 255, 255, 255)
            elif a.dot_edge == 'none': st['dot_stroke'] = (0, 0, 0, 0)
        st['dist_x_px'] = STYLE['dist_x_px'] * dist_f; st['dist_y_px'] = STYLE['dist_y_px'] * dist_f
        if a.dot_spacing: st['dist_x_px'] = st['dist_y_px'] = a.dot_spacing
        if a.dot_size: st['dot_size_px'] = a.dot_size
        if a.dot_color: st['dot_fill'] = tuple(ALL_COLORS[a.dot_color]) + (255,); st['dot_stroke'] = (0, 0, 0, 0)
        hexc = lambda c: '#%02X%02X%02X' % tuple(c[:3])
        if a.fill == 'none': dots = 'off: no fill (--fill none)'
        if a.fill == 'tint': dots = f'replaced by a {a.tint_alpha:.0%} tint (--fill tint)'
        style_info = dict(style_version='v3 test', v3=dict(border_grey=a.v3_border_grey, border_alpha=a.v3_border_alpha, halo_px=a.halo_px, marker_px=a.marker_px, fill=a.fill, tint_alpha=a.tint_alpha, dots=a.dots, order='relief|fill|rock&ice|borders+coast|halo|outline|marker|rivers+lakes', sea_borders=sea_borders, relief_shards=relief_shards, water_streaks=water_streaks, weight_step=a.weight_step), emphasis=a.emphasis, outline_color=hexc(st['line_color']), outline_color_name=cname, outline_width_px=lw,
                          casing=(hexc(st['casing']) + f" {st['casing_px']}px/side") if st['casing'] else None,
                          casing_rule=casing_rule if st['casing'] else None, style_base='legacy' if a.legacy_style else 'v1',
                          dash=a.dash, fill=a.fill,
                          outline_width_rule=line_rule, dots=dots,
                          dot_fill=hexc(st['dot_fill']) if dots_on else None, dot_edge=(hexc(st['dot_stroke']) if st['dot_stroke'][3] else 'none') if dots_on else None,
                          dot_spacing_px=round(st['dist_x_px'], 2) if dots_on else None,
                          color_reason=why, visibility_scores=scores, band_px=int(band.sum()),
                          target_area_px=area_px, interior_px=int_px, visible_parts=int(ncomp), raster_parts_all=int(ncomp_all))
        sym = build_symbol(QgsFillSymbol, QgsSimpleMarkerSymbolLayer, QgsMarkerSymbol, QgsPointPatternFillSymbolLayer,
                           QgsSimpleLineSymbolLayer, Qgis, QColor, Qt, offx, offy, st)
        def part_symbol(kind_):
            sy = sym.clone()
            for i in reversed(range(sy.symbolLayerCount())):
                is_line = isinstance(sy.symbolLayer(i), QgsLineSymbolLayer)
                if (kind_ == 'fill') == is_line: sy.deleteSymbolLayer(i)
            return sy
        fill_img = render([mem_layer([g_draw], 'eco_fill', QgsSingleSymbolRenderer(part_symbol('fill')))], dst, rect, W, H, True, warns)[0] if ((dots_on and a.fill != 'none') or a.fill == 'tint') else None
        dotgrid_img = None; dotgrid_info = None
        if a.fill == 'dots' and a.dot_grid and not a.no_outline:   # raster grid dots replace the QGIS point pattern
            import dotlib; fill_img = None
            pm_ = q2n(render([mem_layer([g_draw], 'dg_poly', simple(fill='0,0,0,255'))], dst, rect, W, H, True, warns)[0])[:, :, 3] > 127
            wm_ = q2n(water)[:, :, 3] > 0
            if ri_img is not None: wm_ |= q2n(ri_img)[:, :, 3] > 0   # Rock and Ice is drawn above the fill: keep dots off it too
            _hm = a.dot_halo if a.dot_halo in ('auto', 'auto-map', 'white', 'dark') else 'white'; _hw = a.dot_halo_px if a.dot_halo in ('auto', 'auto-map', 'white', 'dark') else float(a.dot_halo)
            _tw = None
            if a.dot_mask_tile_water:
                _B = q2n(below)[:, :, :3].astype(int); _tw = (_B[..., 2] > _B[..., 0] + 40) & (_B[..., 2] > 170) & (_B[..., 1] > _B[..., 0])
            dl_, dotgrid_info = dotlib.grid_dots(pm_, wm_, st['line_color'][:3], size=a.dot_size or 3.5, spacing=a.dot_spacing or 22.0, inset=a.dot_inset, halo=_hw, halo_mode=_hm, ground=q2n(below)[:, :, :3], extra_water=_tw)
            dotgrid_img = n2q(dl_); style_info['dot_grid'] = dotgrid_info
        line_img = render([mem_layer([g_line], 'eco_line', QgsSingleSymbolRenderer(part_symbol('line')))], dst, rect, W, H, True, warns)[0]
        if a.small_boost > 0:
            sp_ = []
            for pt in (g_line.asGeometryCollection() if g_line.isMultipart() else [g_line]):
                bb_ = pt.boundingBox(); cl_ = math.cos(math.radians(max(-85.0, min(85.0, bb_.center().y()))))
                if math.sqrt(max(pt.area(), 0) * 111319.49 ** 2 / cl_) / res < 60: sp_.append(pt)
            if sp_:
                st2 = dict(st); st2['line_width_px'] = st['line_width_px'] + a.small_boost
                sym2 = build_symbol(QgsFillSymbol, QgsSimpleMarkerSymbolLayer, QgsMarkerSymbol, QgsPointPatternFillSymbolLayer,
                                    QgsSimpleLineSymbolLayer, Qgis, QColor, Qt, offx, offy, st2)
                for i in reversed(range(sym2.symbolLayerCount())):
                    if not isinstance(sym2.symbolLayer(i), QgsLineSymbolLayer): sym2.deleteSymbolLayer(i)
                sm_img = render([mem_layer(sp_, 'eco_small', QgsSingleSymbolRenderer(sym2))], dst, rect, W, H, True, warns)[0]
                pm = QPainter(line_img); pm.drawImage(0, 0, sm_img); pm.end()
                warns.append(f'small-feature heavy line: {len(sp_)} parts < 60 px drawn +{a.small_boost:g} px (--small-boost)')
        if ri_layer is not None and a.rockice_edge_outline == 'drop' and adj_draw:
            mk = mem_layer(adj_draw, 'ri_mask', simple(fill='0,0,0,255', line='0,0,0,255', width=lw + 1.0 + (2 * st['casing_px'] if st['casing'] else 0), join='round'))
            mask_img = render([mk], dst, rect, W, H, True, warns)[0]
            pm = QPainter(line_img); pm.setCompositionMode(QPainter.CompositionMode_DestinationOut)
            pm.drawImage(0, 0, mask_img); pm.end()
            ri_info['edge_outline'] = 'dropped along Rock and Ice'
        if a.dump_layers:
            dump_lines = q2n(line_img)[:, :, 3].copy()
        ant_info = None
        if ANT:   # Antarctic recipe: whole composite on a 1.5x grid (antarctic_v3.compose), replaces the tile composite below
            # 2026-10-17: frames crossing 180 deg (dst = Mercator lon_0=180). The recipe runs in the shifted space lon' = lon - 180, where
            # Mercator lon_0=180 metres ARE EPSG:3857 metres: every 4326 input is shifted (antarctic_v3.sh84: cut at lon 0/360 and re-unioned at 180),
            # 3031 inputs go through a 180 deg rotation (antarctic_v3.set_shift180), and the masks are rendered in EPSG:3857 over the SAME rect.
            # The tile layers (render_tiles) were already stitched east/west of 180 on the lon_0=180 pixel grid. Non-crossing frames: unchanged.
            sys.path.insert(0, HERE); import antarctic_v3 as _A, shapely as _shp_
            from shapely.geometry import box as _box
            _X180 = dst != merc
            if _X180:
                assert dst == m180, 'V3_ANTARCTIC: unexpected destination CRS'
                assert -O - 1 <= rect.xMinimum() and rect.xMaximum() <= O + 1, 'V3_ANTARCTIC antimeridian: frame must not reach the 0 deg meridian (cut of the shifted space)'
                _A.set_shift180(True); warns.append('V3_ANTARCTIC antimeridian: Antarctic recipe rendered in the shifted space lon - 180 (Mercator lon_0=180)')
            _OSA = min(float(os.environ.get('V3_OS', '1.5')), Ws / W) if os.environ.get('V3_ANT_GRID_TILE') is None else Ws / W
            AW, AH = int(round(W * _OSA)), int(round(H * _OSA))
            def _polys(gg):
                ps = [q for q in _shp_.get_parts(gg) if q.geom_type in ('Polygon', 'MultiPolygon') and not q.is_empty]
                return _shp_.union_all(ps) if ps else _shp_.Polygon()
            def _mask(gs, line_px=None):
                gs = _polys(gs)
                if gs.is_empty: return np.zeros((AH, AW), np.uint8)
                qg = QgsGeometry(); qg.fromWkb(_shp_.to_wkb(gs))
                rnd = simple(line='0,0,0,255', width=line_px, join='round') if line_px else simple(fill='0,0,0,255')
                return q2n(render([mem_layer([qg], 'antmask', rnd)], merc if _X180 else dst, rect, AW, AH, True, warns)[0])[:, :, 3].copy()
            _grid = lambda qi: q2n(downsample(qi, AW, AH))
            relief_s, _gr = fill_gaps(render_tiles([tiles['Relief']], True))
            _g84 = _shp_.from_wkb(bytes(g_draw.asWkb())); _g84 = _shp_.make_valid(_g84)
            if _X180: _g84 = _A.sh84(_g84)
            # all Antarctic ecoregions (fitted from the boundary set where present) in the frame window
            _lo0, _lo1 = math.degrees(rect.xMinimum() / R_EARTH), math.degrees(rect.xMaximum() / R_EARTH)
            _wb = _box(_lo0 - 1, -89.9, _lo1 + 1, -55)
            _wbc = _shp_.get_coordinates(_shp_.segmentize(_wb, 0.25)); _wb31 = _shp_.Polygon(np.c_[_A.T84_31(_wbc[:, 0], _wbc[:, 1])]).buffer(0)
            from osgeo import ogr as _ogr
            _ds = _ogr.Open(a.shp); _L = _ds.GetLayer(0); _L.SetAttributeFilter("REALM = 'Antarctica' AND ECO_ID <> 0"); _ep = []
            _gres, _oth = None, []   # raw RESOLVE target / neighbours (V3_RING_VISIBLE_ROCK region, 2026-10-18)
            for _f in _L:
                _id = _f.GetField('ECO_ID')
                if os.environ.get('V3_RING_VISIBLE_ROCK', '0') not in ('', '0', 'off') or os.environ.get('V3_RING_EMPTYPART_RULE', '0') not in ('', '0', 'off'):   # 10:2x CDT 2026-10-21: also for EMPTYPART_RULE (needs g_resolve; std 117 has visible-rock off)
                    _raw = _A.sh84(_shp_.make_valid(_shp_.from_wkb(bytes(_f.GetGeometryRef().ExportToWkb())))).intersection(_wb)
                    for _nc in os.environ.get('V3_RING_NEIGHBOUR_CUT', '').split(';'):   # 04:1x blueprint: '129:-64,-63.5,-53,-60.5' = ignore 129 on the South Shetlands (127's rock)
                        if _nc.strip() and int(_nc.split(':')[0]) == int(_id) and _id != int(eco_id): _raw = _raw.difference(_A.sh84(_shp_.box(*[float(v) for v in _nc.split(':')[1].split(',')])))
                    if not _raw.is_empty:
                        if _id == int(eco_id): _gres = _raw
                        else: _oth.append(_raw)
                if ANT_BS is not None and _id in ANT_BS: _gg = _A.to84(ANT_BS[_id].intersection(_wb31)).intersection(_wb)
                else: _gg = _A.sh84(_shp_.make_valid(_shp_.from_wkb(bytes(_f.GetGeometryRef().ExportToWkb())))).intersection(_wb)
                if not _gg.is_empty: _ep.append(_gg)
            del _ds
            _ecos = _shp_.union_all(_ep + [_g84]).buffer(0)
            _ri = [_shp_.make_valid(_shp_.from_wkb(bytes(q.asWkb()))) for q in ri_geoms] if ri_geoms else []
            _fm = fmask
            if _X180:
                _ri = [q for q in (_A.sh84(q) for q in _ri) if not q.is_empty]
                _qg = QgsGeometry(); _qg.fromWkb(_shp_.to_wkb(_g84))   # dot-grid polygon mask from the shifted target, same grid as the other masks
                _fm = q2n(render([mem_layer([_qg], 'antfm', simple(fill='0,0,0,255'))], merc, rect, W, H, True, warns)[0])[:, :, 3] > 127; del _qg
            C = dict(rect=rect, W=W, H=H, AW=AW, AH=AH, zt=zt, mask=_mask, below=_grid(below_s), relief=_grid(relief_s), water=_grid(water), admin=_grid(admin_s),
                     ri=_ri, g=_g84, ecos=_ecos, fm=_fm, g_resolve=_gres, others_resolve=_oth, LW=lw, CAS=st['casing_px'], LINE_RGB=tuple(st['line_color'][:3]), CASE_RGB=tuple(st['casing'] or (26, 26, 26)), kind=kind)
            del relief_s
            try: _rgb, ant_info = _A.compose(C)
            finally:
                if _X180: _A.set_shift180(False)
            del C
            if ANT_BSET: ant_info['boundary_set'] = ANT_BSET
            style_info['outline_antarctic'] = ant_info.get('stroke')
            _rgba = np.dstack([_rgb, np.full(_rgb.shape[:2], 255, np.uint8)]); img = n2q(_rgba); del _rgb, _rgba
        else:
            img = QImage(W, H, QImage.Format_ARGB32_Premultiplied); img.fill(QColor(255, 255, 255))
        pa = QPainter(img)
        halo_img = mark_img = None
        if a.halo_px > 0 and st.get('casing') and not a.no_outline:
            # thin strips: a band = the region grown by halo_px, in the outline colour (halo_alpha) with a 1.2 px dark edge -> readable at any scale
            hc = st['casing']; lc = st['line_color']
            hb = q2n(render([mem_layer([g_draw], 'halo', simple(fill='0,0,0,255', line='0,0,0,255', width=2 * a.halo_px, join='round'))], dst, rect, W, H, True, warns)[0])[:, :, 3] > 127
            edge = hb & ~ndi.binary_erosion(hb, iterations=1)
            ha = np.zeros((H, W, 4), np.uint8); ha[hb, :3] = lc[:3]; ha[hb, 3] = int(255 * a.halo_alpha)
            ha[edge, :3] = hc; ha[edge, 3] = 255
            halo_img = n2q(ha)
        if a.marker_px > 0 and not a.no_outline:
            ctr = g_draw.centroid(); lc = st['line_color']; cc = st.get('casing') or (0, 0, 0)
            mk_ = QgsVectorLayer('Point?crs=EPSG:4326', 'marker', 'memory'); ft = QgsFeature(); ft.setGeometry(ctr); mk_.dataProvider().addFeatures([ft])
            m1 = QgsSimpleMarkerSymbolLayer(); m1.setShape(Qgis.MarkerShape.Circle); m1.setSize(2 * a.marker_px); m1.setSizeUnit(Qgis.RenderUnit.Pixels)
            m1.setColor(QColor(0, 0, 0, 0)); m1.setStrokeColor(QColor(*cc)); m1.setStrokeWidth(st['line_width_px'] + 2 * st.get('casing_px', 1.5)); m1.setStrokeWidthUnit(Qgis.RenderUnit.Pixels)
            m2 = m1.clone(); m2.setStrokeColor(QColor(*lc[:3])); m2.setStrokeWidth(st['line_width_px'])
            msy = QgsMarkerSymbol(); msy.changeSymbolLayer(0, m1); msy.appendSymbolLayer(m2); mk_.setRenderer(QgsSingleSymbolRenderer(msy))
            mark_img = render([mk_], dst, rect, W, H, True, warns)[0]
        # v3 order: borders/coast UNDER the outline (continuous along coasts), rivers/lakes ON TOP (readable where the boundary follows them)
        for layer_img in (() if ANT else (below, None if a.no_outline else fill_img, dotgrid_img, ri_img, admin, halo_img, None if a.no_outline else line_img, mark_img, water)):   # bottom -> top
            if layer_img is not None: pa.drawImage(0, 0, layer_img)
        pa.end()

        title = f'{a.title or (title_case(eco_name) + " Ecoregion")} - Relief Map' + (' Zoom' if kind == 'zoom' else '')
        if a.out:
            out = a.out if kind == 'main' else re.sub(r'(\.png)?$', ' Zoom.png', a.out, count=1)
        else:
            out = os.path.join(a.outdir, safe_filename(title) + '.png')
        os.makedirs(os.path.dirname(os.path.abspath(out)), exist_ok=True)
        if a.speck_rings and (kind == 'main' or a.rings_on_zoom) and not a.no_outline:
            import ringlib
            rmask = fmask
            if a.ring_shp:
                _rl = QgsVectorLayer(a.ring_shp, 'ringsrc', 'ogr'); _rl.setSubsetString(f'"ECO_ID" = {int(eco_id)}')
                _rg = [QgsGeometry(ft_.geometry()) for ft_ in _rl.getFeatures()]
                rmask = q2n(render([mem_layer(_rg, 'ringsrc_m', simple(fill='0,0,0,255'))], dst, rect, W, H, True, warns)[0])[:, :, 3] > 127
            if a.ring_groups:
                R_ = []; _gl = []
                for gr_ in json.load(open(a.ring_groups)):
                    _mx = math.radians(gr_['lon']) * 6378137.0; _my = 6378137.0 * math.log(math.tan(math.pi / 4 + math.radians(gr_['lat']) / 2))
                    _px = (_mx - rect.xMinimum()) / rect.width() * W; _py = (rect.yMaximum() - _my) / rect.height() * H
                    _rp = max(a.ring_r, gr_['r_km'] * 1000.0 / math.cos(math.radians(gr_['lat'])) / rect.width() * W)
                    if -_rp < _px < W + _rp and -_rp < _py < H + _rp:
                        R_.append([_px, _py, _rp, 0, 0]); _gl.append(dict(name=gr_['name'], cx=round(_px), cy=round(_py), r=round(_rp, 1)))
                rinfo = dict(mode='hand-set island-group rings (--ring-groups)', rings=_gl, specks_total=0)
            else:
                R_, rinfo = ringlib.find_rings(rmask, a.ring_speck_px, a.ring_skip_near_px, a.ring_cluster_px, a.ring_r, metric=a.ring_metric)
            if R_:
                arr = q2n(img); rgb_ = ringlib.draw_rings(np.ascontiguousarray(arr[:, :, :3]), R_, st['line_color'][:3], a.ring_w, a.ring_casing_px)
                arr = arr.copy(); arr[:, :, :3] = rgb_; img = n2q(arr)
            rinfo.update(ring_source=a.ring_groups or a.ring_shp or 'drawn geometry', ring_r=a.ring_r, ring_w=a.ring_w, casing_px=a.ring_casing_px, speck_px=a.ring_speck_px, skip_near_px=a.ring_skip_near_px, cluster_px=a.ring_cluster_px, metric=a.ring_metric)
            style_info['speck_rings'] = rinfo; warns.append(f"speck rings (Rev 4): {len(R_)} ring(s) around {rinfo.get('specks_total', 0)} speck(s)")
        if a.png_rgb: img = img.convertToFormat(QImage.Format_RGB888)   # opt-in: write the final PNG as RGB (no alpha channel)
        ok = img.save(out, 'png')
        if a.oxipng and ok:   # opt-in: lossless oxipng -o max --strip all + pixel-identity check, original kept only if the check fails
            import subprocess as _sp_
            _r = _sp_.run([os.path.join(HERE, 'final_v3', 'optimize_png.sh'), out], capture_output=True, text=True); warns.append('png optimize: ' + (_r.stdout.strip() or _r.stderr.strip()))
        if a.dump_layers:
            np.savez_compressed(out + '.layers.npz', bg=bg, line_alpha=dump_lines, band=band, line_m=line_m)
        arr = q2n(img)[::16, ::16, :3]
        wfrac = float((arr > 250).all(2).mean())
        if wfrac > 0.2: warns.append(f'{wfrac:.0%} of the image is white -> tiles may have failed to load')
        tr84 = QgsCoordinateTransform(dst, QgsCoordinateReferenceSystem('EPSG:4326'), QgsProject.instance())
        if dst == merc:
            b = tr84.transformBoundingBox(rect); ll = [b.xMinimum(), b.yMinimum(), b.xMaximum(), b.yMaximum()]
        else:
            ll = [wrap(rect.xMinimum() / O * 180 + 180), inv_lat(rect.yMinimum()), wrap(rect.xMaximum() / O * 180 + 180), inv_lat(rect.yMaximum())]
        return dict(eco_name=eco_name, eco_id=eco_id, biome=f0['BIOME_NAME'], realm=f0['REALM'], variant=kind, title=title,
                    file=out, saved=ok, size=[W, H], crs=dst.authid() or 'Mercator lon_0=180 (' + MERC180 + ')',
                    zoom=round(z, 4), tile_zoom=zt, source_vector=os.path.relpath(a.shp, HERE), downsample_factor=round(Ws / W, 4), m_per_px=res,
                    scale_96dpi=round(ms0.scale()), extent=[rect.xMinimum(), rect.yMinimum(), rect.xMaximum(), rect.yMaximum()],
                    extent_lonlat=ll, bbox_px=[round(bw / res), round(bh / res)], effective_margin=eff_margin,
                    n_features=len(feats), style=style_info, antarctic=ant_info, rock_and_ice=ri_info, water_fix=water_fix, aral_fix=aral_fix, cities_removed=cities, framing=framing,
                    warnings=warns)

    kinds = ['main', 'zoom'] if a.variant == 'both' else [a.variant]
    gens = {k: render_variant(k) for k in kinds}
    sc = {k: next(g) for k, g in gens.items()}          # phase 1: frame, layers, visibility scores
    if a.color != 'auto':
        cname, why = a.color, '--color forced'
    elif not a.legacy_style and a.casing == 'black':
        if not any(sc.values()):
            cname, why = V1_DEFAULT, 'no outline in frame; default'
        else:
            comb = {c: min(v[c + '+casing']['score'] for v in sc.values() if v) for c in V1_FAMILY}
            m = comb[V1_DEFAULT]; alt = max((c for c in V1_FAMILY if c != V1_DEFAULT), key=comb.get)
            if m >= V1_OK:
                cname, why = V1_DEFAULT, f'v1 standard: magenta cased (worst-variant p10 dE00 {m} >= {V1_OK})'
            elif comb[alt] - m >= V1_SWITCH_GAIN:
                cname, why = alt, (f'v1 fallback: magenta cased weak here (p10 dE00 {m} < {V1_OK}); {alt} cased scores '
                                   f'{comb[alt]} (+{comb[alt] - m:.1f} >= {V1_SWITCH_GAIN})')
            else:
                cname, why = V1_DEFAULT, f'v1 standard: magenta cased kept (p10 {m} < {V1_OK} but no family colour better by >= {V1_SWITCH_GAIN})'
    elif not any(sc.values()):
        cname, why = 'cyan', 'no outline in frame; default'
    else:
        comb = {c: min(v[c]['score'] for v in sc.values() if v) for c in PALETTE}
        best = max(comb, key=comb.get); cs = comb['cyan']
        if cs >= CYAN_OK:
            cname, why = 'cyan', f'default cyan visible enough (worst-variant p10 dE00 {cs} >= {CYAN_OK})'
        elif comb[best] - cs >= SWITCH_GAIN:
            cname, why = best, f'cyan weak (worst-variant p10 dE00 {cs} < {CYAN_OK}); {best} scores {comb[best]} (+{comb[best] - cs:.1f})'
        else:
            cname, why = 'cyan', f'cyan weak ({cs}) but no palette colour better by >= {SWITCH_GAIN}'
    metas = {}
    for k, g in gens.items():
        try: g.send((cname, why))
        except StopIteration as e: metas[k] = e.value
    if len(metas) == 2:
        mz, mm = metas['zoom'], metas['main']
        dz = mz['zoom'] - mm['zoom']
        rel = dict(zoom_minus_main=round(dz, 3), scale_ratio=round(2 ** dz, 3),
                   same_or_nearly_same_scale=bool(dz < SAME_SCALE_DZ))
        if rel['same_or_nearly_same_scale']:
            mz['warnings'].append(f'Zoom is at (nearly) the same scale as the main map (x{2 ** dz:.2f}); kept anyway')
        mz['relation_to_main'] = rel; mm['relation_to_zoom'] = rel
        mm['other_version'] = os.path.basename(mz['file']); mz['other_version'] = os.path.basename(mm['file'])
    for k, meta in metas.items():
        meta['render_ms_total'] = render_ms[0]
        if isinstance(meta.get('antarctic'), dict) and meta['antarctic'].get('so_bot_ceiling') is not None:   # 2026-10-21 V3_SO_CEILING only (antarctic_v3 / so_ceiling.py)
            meta['so_bot_ceiling'] = meta['antarctic']['so_bot_ceiling']; sys.path.insert(0, os.environ.get('ECOREGIONS_MAPS', os.path.dirname(os.path.abspath(__file__))))
            try:
                import so_ceiling; so_ceiling.write_sources(meta['file'], meta['so_bot_ceiling'])
            except ImportError:
                pass
        with open(meta['file'] + '.json', 'w') as fh: json.dump(meta, fh, indent=1, ensure_ascii=False)
    print(json.dumps({k: dict(file=v['file'], zoom=v['zoom'], margin=v['effective_margin'], color=v['style']['outline_color_name'],
                              dots=v['style']['dots'], warnings=v['warnings']) for k, v in metas.items()}, indent=1, ensure_ascii=False))
    sys.stdout.flush(); sys.stderr.flush()
    os._exit(0)   # skip QgsApplication.exitQgis(): it segfaults on interpreter teardown in this build


if __name__ == '__main__':
    main()
