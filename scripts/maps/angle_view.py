#!/usr/bin/env python3
"""Angle view v2 (world_v1 copy of angle_tests/angle2.py, 2026-10-24): + --fit-bbox lon0,lat0,lon1,lat1 (frame a box instead of the outline),
+ --light-az/--light-elev (one directional VTK light on the draped texture), + full camera/projection sidecar for boundary counting.
angle2.py itself is unchanged.
 Modes:
  plan   --eco N --out plan.json : camera by the framing rule + ground footprint -> far/near texture extents (EPSG:3857)
  render --plan plan.json --far TEX --near TEX --dem DEM.npy --out PNG : drape far+near textures (outline-free) on the DEM,
         draw the ecoregion outline as a 3D draped polyline with constant screen width (black casing + magenta core).
Framing rule: heading = principal-axis azimuth +-50 (whichever is closer to north, clamped +-45), tilt 55, exag 1.5, FOV 30, outline fills FILL (0.6).
Elevation: z = max(E, ZCLAMP) (ZCLAMP = -28 m: the Caspian surface; open sea sits 28 m lower, invisible)."""
import sys, os, json, math, argparse, numpy as np
from osgeo import ogr; ogr.UseExceptions()
import shapely
R = 6378137.0
ap = argparse.ArgumentParser(); ap.add_argument('mode')
ap.add_argument('--gpkg', default=os.environ.get('ECOREGIONS_GPKG', 'ecoregions2017_corrected.gpkg')); ap.add_argument('--eco', type=int); ap.add_argument('--out'); ap.add_argument('--plan'); ap.add_argument('--far'); ap.add_argument('--near')
ap.add_argument('--dem'); ap.add_argument('--exag', type=float, default=1.5); ap.add_argument('--tilt', type=float, default=55)
ap.add_argument('--heading', type=float); ap.add_argument('--fill', type=float, default=0.6); ap.add_argument('--fov', type=float, default=30)
ap.add_argument('--size', default='2400x1400'); ap.add_argument('--ss', type=int, default=2); ap.add_argument('--zclamp', type=float, default=-28)
ap.add_argument('--lw', type=float, default=3.0); ap.add_argument('--casing', type=float, default=1.5); ap.add_argument('--baked', action='store_true')
ap.add_argument('--fit-bbox'); ap.add_argument('--outline-ontop', action='store_true'); ap.add_argument('--outline-hex', default='#FF00FF'); ap.add_argument('--casing-hex', default='#000000'); ap.add_argument('--dist-scale', type=float, default=1.0); ap.add_argument('--aim-dy', type=float, default=0.0); ap.add_argument('--light-az', type=float); ap.add_argument('--light-elev', type=float, default=45); ap.add_argument('--dem-sources', default='')
ap.add_argument('--maxmesh', type=int, default=2600); ap.add_argument('--tex-sources', default='maps-for-free.com relief/water/admin tiles (render_v3.py --no-outline)|RESOLVE Ecoregions 2017 (CC-BY 4.0) outline'); ap.add_argument('--densify', action='store_true'); ap.add_argument('--speck-px', type=float, default=10); ap.add_argument('--dem-smooth', type=float, default=0); ap.add_argument('--rivers-3d', action='store_true'); ap.add_argument('--river-px', type=float, default=4); ap.add_argument('--snap-cells', type=int, default=3); ap.add_argument('--lift-frac', type=float, default=0.0012); ap.add_argument('--tex-flat-blur', type=float, default=0); ap.add_argument('--flat-slope', type=float, default=3.0); ap.add_argument('--river-close', type=int, default=0)
a = ap.parse_args(); W, H = map(int, a.size.split('x'))
merc = lambda lon, lat: (np.radians(lon) * R, R * np.log(np.tan(np.pi / 4 + np.radians(lat) / 2)))

def outline(eco):
    ds = ogr.Open(a.gpkg); L = ds.GetLayer(0); L.SetAttributeFilter(f'ECO_ID={eco}')
    ft = L.GetNextFeature(); g = shapely.from_wkb(bytes(ft.GetGeometryRef().ExportToWkb()))
    # clean: fill small interior rings (<1e-3 deg2): they render as detached loops
    P = [shapely.Polygon(p.exterior, [i for i in p.interiors if shapely.Polygon(i).area > 1e-3]) for p in getattr(g, 'geoms', [g])]
    return P[0] if len(P) == 1 else shapely.MultiPolygon(P)

def camera(mx, my, heading, tilt, fill, fov):
    t, h = math.radians(tilt), math.radians(heading)
    dv = np.array([math.sin(t) * math.sin(h), math.sin(t) * math.cos(h), -math.cos(t)])
    right = np.cross(dv, [0, 0, 1]); right /= np.linalg.norm(right); up = np.cross(right, dv)
    th = math.tan(math.radians(fov) / 2)
    def proj(f, d):
        Q = np.c_[mx, my, np.zeros_like(mx)] - (f - d * dv); zc = Q @ dv
        return (Q @ right) / zc / (th * W / H), (Q @ up) / zc / th
    f = np.array([(mx.min() + mx.max()) / 2, (my.min() + my.max()) / 2, 0.0]); d = 3 * max(np.ptp(mx), np.ptp(my))
    fwdg = np.array([dv[0], dv[1], 0]); fwdg /= np.linalg.norm(fwdg)
    for _ in range(4):
        lo, hi = 0.05 * d, 20 * d
        for _ in range(40):
            mid = (lo + hi) / 2; px, py = proj(f, mid)
            lo, hi = (mid, hi) if max(np.abs(px).max(), np.abs(py).max()) > fill else (lo, mid)
        d = hi; px, py = proj(f, d); cx, cy = (px.min() + px.max()) / 2, (py.min() + py.max()) / 2
        f = f + right * cx * th * W / H * d + fwdg * cy * th * d / math.cos(t)
    d = d * a.dist_scale; f = f + fwdg * a.aim_dy * th * d / math.cos(t)   # opt-in: closer camera / subject lowered by aim_dy (ndc)
    def ground(sx, sy):   # screen ndc -> z=0 ground point
        ray = dv + right * sx * th * W / H + up * sy * th; cam = f - d * dv
        s = -cam[2] / ray[2]; return cam + s * ray
    return dict(f=f.tolist(), d=d, dv=dv.tolist()), ground

if a.mode == 'plan':
    if a.fit_bbox:
        b = list(map(float, a.fit_bbox.split(','))); t = np.linspace(0, 1, 50)
        c = np.r_[np.c_[b[0] + (b[2] - b[0]) * t, np.full(50, b[1])], np.c_[np.full(50, b[2]), b[1] + (b[3] - b[1]) * t], np.c_[b[2] - (b[2] - b[0]) * t, np.full(50, b[3])], np.c_[np.full(50, b[0]), b[3] - (b[3] - b[1]) * t]]
    else:
        g = outline(a.eco); c = shapely.get_coordinates(g.boundary); c = c[::max(1, len(c) // 20000)]
    mx, my = merc(c[:, 0], c[:, 1])
    P = np.c_[mx - mx.mean(), my - my.mean()]; w, v = np.linalg.eigh(P.T @ P); ax = v[:, 1]
    az = (math.degrees(math.atan2(ax[0], ax[1])) + 180) % 180
    fold = lambda x: ((x + 90) % 180) - 90
    heading = a.heading if a.heading is not None else max(-45, min(45, min((fold(az - 50), fold(az + 50)), key=abs)))
    cam, ground = camera(mx, my, heading, a.tilt, a.fill, a.fov)
    edge = [ground(sx, sy) for sx in np.linspace(-1, 1, 9) for sy in (-1, 1)] + [ground(sx, sy) for sx in (-1, 1) for sy in np.linspace(-1, 1, 9)]
    E = np.array(edge); fx0, fy0, fx1, fy1 = E[:, 0].min(), E[:, 1].min(), E[:, 0].max(), E[:, 1].max()
    m = 0.06 * max(fx1 - fx0, fy1 - fy0); far = [fx0 - m, fy0 - m, fx1 + m, fy1 + m]
    # near field = ground under the lower 55% of the frame
    N = np.array([ground(sx, sy) for sx in np.linspace(-1, 1, 9) for sy in np.linspace(-1, 0.1, 6)])
    m2 = 0.04 * (N[:, 0].max() - N[:, 0].min()); near = [N[:, 0].min() - m2, N[:, 1].min() - m2, N[:, 0].max() + m2, N[:, 1].max() + m2]
    # texture resolution: ~1 texture px per screen px at the bottom edge (near), far texture 5000 px on its long side
    b0, b1 = ground(-1, -1), ground(1, -1); res_near = max(250.0, np.linalg.norm(b1 - b0) / (1.5 * W))
    def size(e, res): return [int(round((e[2] - e[0]) / res)), int(round((e[3] - e[1]) / res))]
    res_far = max(far[2] - far[0], far[3] - far[1]) / 5000
    sn = size(near, res_near)
    if max(sn) > 5000: res_near *= max(sn) / 5000; sn = size(near, res_near)
    plan = dict(fit_bbox=a.fit_bbox, eco_id=a.eco, heading=round(heading, 2), principal_axis_az=round(az, 1), tilt=a.tilt, exag=a.exag, fov=a.fov, fill=a.fill, dist_scale=a.dist_scale, aim_dy=a.aim_dy,
                camera=cam, far_extent=[round(v) for v in far], far_size=size(far, res_far), far_m_per_px=round(res_far),
                near_extent=[round(v) for v in near], near_size=sn, near_m_per_px=round(res_near))
    json.dump(plan, open(a.out, 'w'), indent=1); print(json.dumps(plan)); sys.exit()

# ---------------- render ----------------
import pyvista as pv
from PIL import Image
from scipy.ndimage import map_coordinates
plan = json.load(open(a.plan)); cam = plan['camera']; f = np.array(cam['f']); d = cam['d']; dv = np.array(cam['dv'])
fe = json.load(open(a.far + '.json'))['extent']; x0, y0, x1, y1 = fe
E = np.load(a.dem); ny, nx = E.shape
if a.dem_smooth > 0:
    from scipy.ndimage import gaussian_filter as _gf; E = _gf(np.maximum(E, a.zclamp).astype(np.float32), a.dem_smooth)
latc = math.degrees(2 * math.atan(math.exp(((y0 + y1) / 2) / R)) - math.pi / 2); k = 1 / math.cos(math.radians(latc))
step = max(1, int(math.ceil(max(nx, ny) / a.maxmesh)))
Es = E[::step, ::step]; sny, snx = Es.shape
xs = np.linspace(x0, x1, snx); ys = np.linspace(y1, y0, sny); X, Y = np.meshgrid(xs, ys)
Z = np.maximum(Es, a.zclamp) * k * a.exag
grid = pv.StructuredGrid(X.astype(np.float64), Y.astype(np.float64), Z.astype(np.float64))
def tc(mesh, ext):
    p = mesh.points; mesh.active_texture_coordinates = np.c_[(p[:, 0] - ext[0]) / (ext[2] - ext[0]), (p[:, 1] - ext[1]) / (ext[3] - ext[1])].astype(np.float32)
pv.OFF_SCREEN = True
p = pv.Plotter(off_screen=True, window_size=(W * a.ss, H * a.ss)); p.set_background((0.62, 0.70, 0.93))
LIT = a.light_az is not None; MAT = dict(ambient=0.55, diffuse=0.6, specular=0.0) if LIT else {}
if LIT:
    p.remove_all_lights(); la, le = math.radians(a.light_az), math.radians(a.light_elev)
    L = pv.Light(light_type='scene light', positional=False); L.position = (math.sin(la) * math.cos(le), math.cos(la) * math.cos(le), math.sin(le)); L.focal_point = (0, 0, 0); L.intensity = 1.0; p.add_light(L)
info = dict(dem_smooth_sigma_cells=a.dem_smooth, plan=a.plan, far=a.far, near=a.near, dem=a.dem, zclamp=a.zclamp, mesh=[sny, snx])
if a.near:
    ne = json.load(open(a.near + '.json'))['extent']
    cc = grid.cell_centers().points
    inn = (cc[:, 0] >= ne[0]) & (cc[:, 0] <= ne[2]) & (cc[:, 1] >= ne[1]) & (cc[:, 1] <= ne[3])
    near_m = grid.extract_cells(np.nonzero(inn)[0]); far_m = grid.extract_cells(np.nonzero(~inn)[0])
    tc(near_m, ne); tc(far_m, fe)
    p.add_mesh(far_m, texture=pv.Texture(np.asarray(Image.open(a.far).convert('RGB'))), lighting=LIT, **MAT)
    p.add_mesh(near_m, texture=pv.Texture(np.asarray(Image.open(a.near).convert('RGB'))), lighting=LIT, **MAT)
else:
    TEX = np.asarray(Image.open(a.far).convert('RGB')).copy(); river_info = None
    if a.rivers_3d:
        from scipy import ndimage as ndi; from skimage.morphology import skeletonize
        t = TEX.astype(int); rm = (t[..., 2] - t[..., 0] > 60) & (t[..., 2] - t[..., 1] > 60) & (t[..., 0] < 120) & (t[..., 2] < 200); rfaint = (t[..., 2] - np.maximum(t[..., 0], t[..., 1]) > 12) & ~ndi.binary_opening((t[..., 2] > 200) & (t[..., 2] - t[..., 0] > 40), iterations=3)
        rmd = ndi.binary_dilation(rm | rfaint, iterations=2)
        idx = ndi.distance_transform_edt(rmd, return_distances=False, return_indices=True)
        fill = TEX[idx[0], idx[1]]; bl = np.dstack([ndi.uniform_filter(fill[..., c].astype(np.float32), 5) for c in range(3)])
        TEX[rmd] = bl[rmd].astype(np.uint8)
        if a.river_close > 0: rm = ndi.binary_closing(rm | (rfaint & ndi.binary_dilation(rm, iterations=a.river_close)), iterations=a.river_close)   # opt-in: bridge gaps of thin AA lines in coarse textures
        sk = skeletonize(rm); jj, ii = np.nonzero(sk); TH, TW = rm.shape
        lab = -np.ones(rm.shape, np.int64); lab[jj, ii] = np.arange(len(jj))
        px = x0 + (ii + 0.5) / TW * (x1 - x0); py = y1 - (jj + 0.5) / TH * (y1 - y0)
        # snap to local DEM low within snap_cells
        ci = np.rint((px - x0) / (x1 - x0) * (nx - 1)).astype(int); ri = np.rint((y1 - py) / (y1 - y0) * (ny - 1)).astype(int)
        R_ = a.snap_cells; best = np.full(len(ci), np.inf); bc = ci.copy(); br = ri.copy()
        for dr in range(-R_, R_ + 1):
            for dc in range(-R_, R_ + 1):
                if dr * dr + dc * dc > R_ * R_: continue
                rr = np.clip(ri + dr, 0, ny - 1); cc_ = np.clip(ci + dc, 0, nx - 1); v = E[rr, cc_] + 0.05 * (dr * dr + dc * dc)
                b_ = v < best; best[b_] = v[b_]; bc[b_] = cc_[b_]; br[b_] = rr[b_]
        sx = x0 + bc / (nx - 1) * (x1 - x0); sy = y1 - br / (ny - 1) * (y1 - y0)
        # edges between 8-neighbour skeleton pixels
        ed = []
        for dj, di in ((0, 1), (1, 0), (1, 1), (1, -1)):
            a_ = lab[max(0, -dj):TH - max(0, dj), max(0, -di):TW - max(0, di)]; b2 = lab[max(0, dj):TH - max(0, -dj) if dj < 0 else TH, max(0, di):TW if di >= 0 else TW + di]
            b2 = lab[max(0, dj):TH + min(0, dj), max(0, di):TW + min(0, di)]; a_ = lab[max(0, -dj):TH - max(0, dj), max(0, -di):TW - max(0, di)]
            k_ = (a_ >= 0) & (b2 >= 0); ed.append(np.c_[a_[k_], b2[k_]])
        ed = np.vstack(ed)
        # smooth snapped positions along the graph (Laplacian, 6 iters) so lines stay continuous
        n = len(sx); deg = np.bincount(ed.ravel(), minlength=n).astype(float)
        for _ in range(6):
            ax_ = np.bincount(ed[:, 0], sx[ed[:, 1]], n) + np.bincount(ed[:, 1], sx[ed[:, 0]], n); ay_ = np.bincount(ed[:, 0], sy[ed[:, 1]], n) + np.bincount(ed[:, 1], sy[ed[:, 0]], n)
            m_ = deg > 0; sx[m_] = 0.5 * sx[m_] + 0.5 * ax_[m_] / deg[m_]; sy[m_] = 0.5 * sy[m_] + 0.5 * ay_[m_] / deg[m_]
        # z = min of DEM in a 3x3 window around the final point (sits in the valley floor)
        fc = (sx - x0) / (x1 - x0) * (nx - 1); fr = (y1 - sy) / (y1 - y0) * (ny - 1)
        zs = map_coordinates(np.maximum(E, a.zclamp), [fr, fc], order=1, mode='nearest')
        rz = zs * k * a.exag
        river_pts = np.c_[sx, sy, rz]; river_lines = np.c_[np.full(len(ed), 2), ed].ravel()
        river_info = dict(source='texture water lines (maps-for-free) vectorised: skeleton of dark-blue pixels, removed from the texture (nearest-colour fill), redrawn as 3D draped lines', snap=f'each skeleton point moved to the lowest smoothed-DEM cell within {a.snap_cells} cells (~{a.snap_cells*(x1-x0)/(nx-1):.0f} m), then 6 Laplacian smoothing passes along the line graph', width_px=a.river_px, n_points=int(n), n_segments=int(len(ed)), colour='#00007F', river_close=a.river_close)
    if a.tex_flat_blur > 0:   # de-band: blur the baked hillshade only on flat ground (weight from DEM slope), ridges untouched
        from scipy import ndimage as ndi
        gy, gx = np.gradient(np.maximum(E, a.zclamp).astype(np.float32)); sl = np.hypot(gx, gy)
        TH_, TW_ = TEX.shape[:2]; slt = ndi.zoom(sl, (TH_ / sl.shape[0], TW_ / sl.shape[1]), order=1)[:TH_, :TW_]
        slt = np.pad(slt, ((0, TH_ - slt.shape[0]), (0, TW_ - slt.shape[1])), mode='edge')
        w = np.clip(1 - slt / a.flat_slope, 0, 1)[..., None]; w = ndi.gaussian_filter(w, (3, 3, 0))
        bl = np.dstack([ndi.gaussian_filter(TEX[..., c].astype(np.float32), a.tex_flat_blur) for c in range(3)])
        TEX = np.clip(TEX * (1 - w) + bl * w, 0, 255).astype(np.uint8); info['tex_flat_blur'] = dict(sigma_px=a.tex_flat_blur, full_below_slope_m_per_cell=a.flat_slope, note='diagonal banding on the plain is in the baked hillshade texture (mesh is unlit), so it is blurred where the DEM is flat')
    tc(grid, fe); p.add_mesh(grid, texture=pv.Texture(TEX), lighting=LIT, **MAT)
if not a.baked:
    g = outline(plan['eco_id']); lift = a.lift_frac * d
    rings = []
    cam_pos = f - d * dv; th2 = math.tan(math.radians(plan['fov']) / 2); specks = []
    def ringlist(poly):
        c = np.asarray(poly.exterior.coords); mx, my = merc(c[:, 0], c[:, 1])
        cx, cy = mx.mean(), my.mean(); dist = np.linalg.norm(cam_pos - np.array([cx, cy, 0.0]))
        pxpm = H / (2 * th2 * dist); span = max(np.ptp(mx), np.ptp(my)) * pxpm
        if span < a.speck_px or len(c) < 4:   # speck fallback: min-size ring, never dropped
            rr = a.speck_px / 2 / pxpm; t = np.linspace(0, 2 * np.pi, 49)
            specks.append(dict(lon=float(c[:, 0].mean()), lat=float(c[:, 1].mean()), span_px=round(float(span), 2), ring_radius_m=round(float(rr), 1)))
            return [np.c_[cx + rr * np.cos(t), cy + rr * np.sin(t)]]
        out = []
        for ring in [poly.exterior] + list(poly.interiors):
            c = np.asarray(ring.coords)
            if len(c) < 4: continue
            out.append(np.c_[merc(c[:, 0], c[:, 1])])
        return out
    for poly in getattr(g, 'geoms', [g]):
        for xy in ringlist(poly):
            mx, my = xy[:, 0], xy[:, 1]
            if a.densify:   # world_v1: densify the ring to ~1 DEM cell so draped segments follow the terrain (no chords hidden under ridges); no vertex removed
                cell = (x1 - x0) / (nx - 1); dd = shapely.segmentize(shapely.LineString(np.c_[mx, my]), cell); cc = shapely.get_coordinates(dd); mx, my = cc[:, 0], cc[:, 1]
            ci = (mx - x0) / (x1 - x0) * (nx - 1); ri = (y1 - my) / (y1 - y0) * (ny - 1)
            ez = map_coordinates(np.maximum(E, a.zclamp), [ri, ci], order=1, mode='nearest') * k * a.exag
            rings.append(np.c_[mx, my, ez])
    def polyset(dz):
        pts = []; lines = []; o = 0
        for r in rings:
            pts.append(r + [0, 0, dz]); lines += [len(r)] + list(range(o, o + len(r))); o += len(r)
        m = pv.PolyData(np.vstack(pts)); m.lines = np.array(lines); return m
    if a.rivers_3d:
        rmesh = pv.PolyData(river_pts + [0, 0, lift * 0.6]); rmesh.lines = river_lines
        p.add_mesh(rmesh, color=(0, 0, 127 / 255), line_width=a.river_px * a.ss, lighting=False)
        info['rivers_3d'] = river_info
    if a.outline_ontop: info['outline_ontop'] = True
    else:
      p.add_mesh(polyset(lift), color='black', line_width=(a.lw + 2 * a.casing) * a.ss, lighting=False)
      p.add_mesh(polyset(lift * 1.15), color=(1.0, 0.0, 1.0), line_width=a.lw * a.ss, lighting=False)
    info.update(densified_to_dem_cell=a.densify, outline='3D draped polyline, constant screen width', lw_px=a.lw, casing_px=a.casing, lift_m=round(lift), speck_fallback=f'parts < {a.speck_px} px on screen (or <4 coords) drawn as a {a.speck_px} px-diameter 3D ring at their centroid; none dropped', specks=specks)
p.camera.position = tuple(f - d * dv); p.camera.focal_point = tuple(f); p.camera.up = (0, 0, 1); p.camera.view_angle = plan['fov']
p.camera.clipping_range = (d * 0.05, d * 10)
shot = p.screenshot(return_img=True); C = p.camera
if not a.baked and a.outline_ontop:   # 2D overlay of the projected 3D ring: one continuous constant-width line on top (ridges never break it)
    from PIL import ImageDraw
    shot = np.asarray(Image.fromarray(shot).convert('RGB').resize((W, H), Image.LANCZOS)); Wr, Hr = W, H; Mx = np.array([[C.GetCompositeProjectionTransformMatrix(Wr / Hr, -1, 1).GetElement(i, j) for j in range(4)] for i in range(4)])
    im = Image.fromarray(shot).convert('RGB'); dr = ImageDraw.Draw(im); hx = lambda h: tuple(int(h.lstrip('#')[i:i + 2], 16) for i in (0, 2, 4))
    sc = []
    for r in rings:
        P4 = np.c_[r + [0, 0, lift], np.ones(len(r))] @ Mx.T; ok = P4[:, 3] > 0
        X = (P4[:, 0] / P4[:, 3] + 1) / 2 * Wr; Y = (1 - P4[:, 1] / P4[:, 3]) / 2 * Hr; sc.append([(float(x), float(y)) for x, y, o in zip(X, Y, ok) if o])
    for col, wpx in ((hx(a.casing_hex), (a.lw + 2 * a.casing)), (hx(a.outline_hex), a.lw)):
        for pts in sc:
            if len(pts) > 1:
                dr.line(pts, fill=col, width=int(round(wpx)), joint='curve')
                rad = wpx / 2
                for x, y in (pts[0], pts[-1]): dr.ellipse([x - rad, y - rad, x + rad, y + rad], fill=col)
    shot = np.asarray(im)
    info['outline'] = f'3D outline (vertices on the DEM surface + lift) projected with the VTK camera and drawn as a 2D overlay on top: one continuous constant-width line, core {a.outline_hex} {a.lw}px, dark edge {a.casing_hex} {a.casing}px each side'
    info['outline_hex'] = a.outline_hex; info['casing_hex'] = a.casing_hex
info['camera_sidecar'] = dict(position=list(C.position), focal_point=list(C.focal_point), view_up=list(C.up), view_angle_deg=C.view_angle,
    projection='perspective', parallel_projection=bool(C.parallel_projection), parallel_scale=C.parallel_scale, clipping_range=list(C.clipping_range),
    view_azimuth_deg=plan['heading'], camera_azimuth_from_target_deg=(plan['heading'] + 180) % 360, elevation_above_horizon_deg=90 - plan['tilt'],
    image_size=[W, H], supersample=a.ss, render_size=[W * a.ss, H * a.ss],
    dem_crs='EPSG:3857 (DEM resampled onto the far-texture extent grid)', dem_grid=dict(extent=fe, shape=[ny, nx], mesh_step=step),
    lonlat_to_scene=dict(x='R*radians(lon), R=6378137 (EPSG:3857 x)', y='R*ln(tan(pi/4+radians(lat)/2)) (EPSG:3857 y)',
        z=f'max(E, {a.zclamp}) * k * exag, E = GLO-30 height (m, EGM2008) bilinear at (x,y); k = 1/cos(lat_c) = {k!r} (Mercator scale at lat_c = {latc!r}); exag = {a.exag}'),
    vertical_exaggeration=a.exag, mercator_k=k, light=dict(azimuth_deg=a.light_az, elevation_deg=a.light_elev, type='directional VTK scene light; ambient 0.55 diffuse 0.6') if LIT else None,
    world_to_pixel='VTK: p.camera.GetCompositeProjectionTransformMatrix(W/H, -1, 1) -> NDC; px = (ndc_x+1)/2*W, py = (1-ndc_y)/2*H (origin top-left)',
    elevation_sources=[s for s in a.dem_sources.split('|') if s], texture_sources=[t for t in a.tex_sources.split('|') if t])
p.close()
Image.fromarray(shot).convert('RGB').resize((W, H), Image.LANCZOS).save(a.out, optimize=True)
info = dict(eco_id=plan['eco_id'], size=[W, H], **info)
info.update(plan=os.path.abspath(a.plan), dem=os.path.abspath(a.dem), far=os.path.abspath(a.far), dem_row0_is_north=True,
    dem_row0_note='row 0 of the DEM .npy is the north edge (y = extent ymax); mesh ys = linspace(ymax, ymin)',
    lift_m_after_exaggeration=True, lift_note=f'lift_m ({a.lift_frac} x camera distance) is added in scene metres to the already exaggerated outline z, i.e. it is not multiplied by exag')
json.dump(info, open(a.out + '.json', 'w'), indent=1); print(json.dumps({k: info[k] for k in ('eco_id','size','mesh','lift_m')}))
