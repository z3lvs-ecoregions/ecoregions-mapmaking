#!/usr/bin/env python3
# draw_flat_outline.py ECO PNG [--gpkg PATH]  : draw RESOLVE outline on top of a --no-outline flat render (EPSG:3857 extent from PNG.json); cyan core + dark edge, exact colours, no AA
import sys, os, json, numpy as np, shapely
from osgeo import ogr; ogr.UseExceptions()
from PIL import Image, ImageDraw
# Usage: draw_flat_outline.py ECO PNG [--gpkg PATH]
args = sys.argv[1:]
gpkg = os.environ.get('ECOREGIONS_GPKG', 'ecoregions2017_corrected.gpkg')
if '--gpkg' in args:
    i = args.index('--gpkg'); gpkg = args[i+1]; del args[i:i+2]
eco, png = int(args[0]), args[1]; LW, CAS, CORE, EDGE, SPECK = 6, 1, (255,0,255), (40,40,40), 10
R = 6378137.0; merc = lambda lon, lat: (np.radians(lon) * R, R * np.log(np.tan(np.pi / 4 + np.radians(lat) / 2)))
ds = ogr.Open(gpkg); L = ds.GetLayer(0); L.SetAttributeFilter(f'ECO_ID={eco}')
ft = L.GetNextFeature(); g = shapely.from_wkb(bytes(ft.GetGeometryRef().ExportToWkb()))
info = json.load(open(png + '.json')); x0, y0, x1, y1 = info['extent']
im = Image.open(png).convert('RGB'); W, H = im.size; sx = W / (x1 - x0); sy = H / (y1 - y0)
lines = []; specks = 0
for p in getattr(g, 'geoms', [g]):
    for ring in [p.exterior] + [i for i in p.interiors if shapely.Polygon(i).area > 1e-3]:  # fill small interior rings (<1e-3 deg2) so single polygon draws as one line
        c = np.asarray(ring.coords); mx, my = merc(c[:, 0], c[:, 1]); X = (mx - x0) * sx; Y = (y1 - my) * sy
        if max(np.ptp(X), np.ptp(Y)) < SPECK:
            if ring is not p.exterior: continue
            t = np.linspace(0, 2*np.pi, 49); X = X.mean() + SPECK/2*np.cos(t); Y = Y.mean() + SPECK/2*np.sin(t); specks += 1
        lines.append(list(zip(X.tolist(), Y.tolist())))
dr = ImageDraw.Draw(im)
for col, w in ((EDGE, LW + 2*CAS), (CORE, LW)):
    for pts in lines:
        dr.line(pts, fill=col, width=w, joint='curve'); r = w/2
        for x, y in (pts[0], pts[-1]): dr.ellipse([x-r, y-r, x+r, y+r], fill=col)
im.save(png)
a = np.asarray(im); n255 = int((a == np.array(CORE)).all(2).sum()); n40 = int((a == 40).all(2).sum())
info['outline'] = dict(method='flatoutline.py: RESOLVE 2017 outline drawn as 2D overlay on top of the finished render (base rendered with render_v3_dem.py --no-outline): one unbroken constant-width line, no antialiasing', core='#FF00FF', core_px=LW, edge='#282828', edge_px_each_side=CAS, rings=len(lines), speck_rings=specks, px_255=n255, px_40=n40)
info.setdefault('style', {})['outline_color'] = '#FF00FF'; info['style']['outline_width_px'] = LW; info['style']['casing'] = f'#282828 {CAS}px/side'
json.dump(info, open(png + '.json', 'w'), indent=1); print(json.dumps(info['outline']))
