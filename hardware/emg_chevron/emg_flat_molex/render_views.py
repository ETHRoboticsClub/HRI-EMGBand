"""Render the 5-row flex (a) folded, skin side + band side, and (b) inside a closed band.
Pure painter's algorithm on small tiles of the real board outline, mapped onto 3D surfaces."""
import json, math, sys
import numpy as np
from shapely.geometry import Polygon, box, Point, MultiPolygon
from shapely.ops import unary_union
from shapely import segmentize
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.path import Path
from matplotlib.patches import PathPatch

G = json.load(open(sys.argv[1] if len(sys.argv) > 1 else "out_compact5/geometry.json"))
OUT = sys.argv[2] if len(sys.argv) > 2 else "out_compact5"
FLAT = not G["fold_lines"]
ER = G["params"].get("ELECTRODE_D", 8.0) / 2          # raised electrode radius

P = [Polygon(r) for r in G["outline_rings"]]
P.sort(key=lambda p: -p.area)
board = P[0]
for h in P[1:]:
    board = board.difference(h)
for h in G["holes"]:
    board = board.difference(Point(h["x"], h["y"]).buffer(h["d"] / 2, quad_segs=6))
stiff = unary_union([Polygon(s).buffer(0) for s in G["stiffener_polys"]])
stiff_f = unary_union([Polygon(s) for s in G.get("stiffener_front_polys", [])]) if G.get("stiffener_front_polys") else None
elec = [f for f in G["footprints"] if f["ref"].startswith("E")]
J1 = [f for f in G["footprints"] if f["ref"] == "J1"][0]
X0, Y0, X1, Y1 = board.bounds
if FLAT:
    YT, YB = Y0 - 1, Y1 + 1                           # nothing folds
else:
    (FT, _), (FB, _) = G["fold_lines"]
    YT, YB = FT[1], FB[1]

FLEX = np.array([0.80, 0.55, 0.20]); STIFF = np.array([0.92, 0.74, 0.38]); GOLD = np.array([0.98, 0.83, 0.45])


def polys(g):
    if g.is_empty: return []
    if g.geom_type == "Polygon": return [g]
    return [q for q in getattr(g, "geoms", []) if q.geom_type == "Polygon" and not q.is_empty]


class Scene:
    def __init__(s, az, el, zsort=False):
        s.zsort = zsort
        a, e = math.radians(az), math.radians(el)
        s.view = np.array([math.cos(e) * math.cos(a), math.cos(e) * math.sin(a), math.sin(e)])   # towards camera
        up = np.array([0, 0, 1.0]); r = np.cross(up, s.view); r /= np.linalg.norm(r)
        s.right, s.up = r, np.cross(s.view, r)
        s.tiles = []

    def proj(s, p):
        return np.array([p @ s.right, p @ s.up]), p @ s.view

    def add(s, geom2d, f3d, normal, color, alpha=1.0, ec=None, shade=True, both=False, lw=0.0, bias=0.0, key=None):
        """geom2d: shapely polygon in material coords; f3d(x,y)->3D point; normal(x,y)->unit normal."""
        for g in polys(geom2d):
            g = segmentize(g, 0.6)
            if g.is_empty or g.area < 1e-6:
                continue
            c = g.representative_point()
            n = normal(c.x, c.y)
            facing = n @ s.view
            if facing <= 0 and not both:
                continue
            verts, codes, depth = [], [], []
            for ring in [g.exterior] + list(g.interiors):
                pts = [f3d(x, y) for x, y in ring.coords]
                for i, p in enumerate(pts):
                    xy, d = s.proj(p); verts.append(xy)
                    depth.append(p[2] * (1 if s.view[2] > 0 else -1) * 100 + d if s.zsort else d)
                    codes.append(Path.MOVETO if i == 0 else Path.LINETO)
                codes[-1] = Path.CLOSEPOLY
            k = 0.55 + 0.45 * abs(facing) if shade else 1.0
            if key is None: dk = float(np.mean(depth))
            else:
                kv = key(c.x, c.y); dk = float(kv) if np.ndim(kv) == 0 else float(kv @ s.view)
            s.tiles.append((dk + bias, Path(np.array(verts), codes), np.clip(color * k, 0, 1), alpha, ec, lw))

    def draw(s, ax):
        for d, path, col, al, ec, lw in sorted(s.tiles, key=lambda t: t[0]):
            ax.add_patch(PathPatch(path, fc=col, ec=ec if ec is not None else col, lw=lw if ec is not None else 0.15, alpha=al))
        ax.set_aspect("equal"); ax.axis("off"); ax.autoscale_view()


def strips(g, axis, edges):
    """cut geometry into slices along x (axis 0) or y (axis 1) at the given edges"""
    out = []
    for a, b in zip(edges[:-1], edges[1:]):
        bx = box(a, -1e4, b, 1e4) if axis == 0 else box(-1e4, a, 1e4, b)
        q = g.intersection(bx)
        if not q.is_empty: out.append(q)
    return out


# ------------------------------------------------------------------ (a) folded
def fold_map(r_top=1.0, r_bot=1.7):
    """3D position of a flat-board point after both loop zones are folded behind (towards -z)."""
    def f(x, y):
        if YT <= y <= YB:
            return np.array([x, -y, 0.0])
        if y < YT:
            u, yf, r, sg = YT - y, YT, r_top, +1
        else:
            u, yf, r, sg = y - YB, YB, r_bot, -1
        if u < math.pi * r:
            th = u / r
            yy = yf - sg * r * math.sin(th)
            z = -(r - r * math.cos(th))
        else:
            yy = yf + sg * (u - math.pi * r)
            z = -2 * r
        return np.array([x, -yy, z])

    def n(x, y, eps=0.05):
        p = f(x, y); px = f(x + eps, y) - p; py = f(x, y + eps) - p
        v = -np.cross(px, py); return v / (np.linalg.norm(v) + 1e-12)   # +z = skin side
    return f, n


def folded_scene(az, el, side):
    sc = Scene(az, el, zsort=True)       # stack of parallel layers: sort by height in the stack
    f, n_front = fold_map()
    nb = lambda x, y: -n_front(x, y)
    regions = [(box(X0 - 1, YT, X1 + 1, YB), np.arange(X0 - 1, X1 + 2, 6.0), 0),
               (box(X0 - 1, Y0 - 1, X1 + 1, YT), np.concatenate([np.arange(YT - 3.2, YT + 0.01, 0.4)[::-1], np.arange(YT - 4, Y0 - 3, -3.0)])[::-1], 1),
               (box(X0 - 1, YB, X1 + 1, Y1 + 1), np.concatenate([np.arange(YB, YB + 5.4, 0.4), np.arange(YB + 6, Y1 + 3, 3.0)]), 1)]
    for reg, edges, axis in regions:
        part = board.intersection(reg)
        for tile in strips(part, axis, np.sort(edges)):
            for t2 in (strips(tile, 0, np.arange(X0 - 1, X1 + 8, 8.0)) if axis == 1 else [tile]):
                sc.add(t2, f, n_front, FLEX)                 # skin face
                sc.add(t2, f, nb, FLEX * 0.92)               # back face
                st = stiff.intersection(t2)
                if not st.is_empty:
                    sc.add(st, lambda x, y: f(x, y) - 0.06 * n_front(x, y), nb, STIFF)
    if stiff_f is not None:
        sc.add(stiff_f, lambda x, y: f(x, y) + np.array([0, 0, 0.06]), n_front, STIFF)
    for e in elec:   # electrode discs (8 mm, 0.8 mm proud) on the skin face
        d = Point(e["x"], e["y"]).buffer(ER, quad_segs=12)
        sc.add(d, lambda x, y: f(x, y) + np.array([0, 0, 0.8]), n_front, GOLD, ec=(0.45, 0.3, 0.05), lw=0.3)
    # J1 on the back of the tail
    jb = box(J1["x"] - 2.6, J1["y"] - 22.5, J1["x"] + 2.6, J1["y"] + 22.5)
    sc.add(jb, lambda x, y: f(x, y) + np.array([0, 0, -2.2]), nb, np.array([0.18, 0.18, 0.2]), ec="k", lw=0.3)
    return sc


def fig_folded():
    fig, axs = plt.subplots(2, 1, figsize=(13, 9.2), dpi=170)
    d = "%d mm" % (2 * ER)
    views = ([(-90 + 6, 50, "skin", "Skin side: islands and raised %s electrodes; serpentines flat above and below, starting at the latches" % d),
              (-90 - 6, -50, "back", "Band side: stiffener discs behind each electrode and on the sewing latches")] if FLAT else
             [(-90 + 6, 50, "skin", "Skin side: islands and raised %s electrodes; loops folded out of sight" % d),
              (-90 - 6, -50, "back", "Band side: the folded loop zones lie on the back of the islands")])
    for ax, (az, el, side, title) in zip(axs, views):
        sc = folded_scene(az, el, side)
        sc.draw(ax)
        ax.set_title(title, fontsize=11, loc="left")
    fig.suptitle(f"{len(elec)}-electrode flex, {'flat (nothing folds)' if FLAT else 'folded'} (rendered from the board geometry, unstretched)", fontsize=13, x=0.02, ha="left")
    fig.tight_layout()
    fig.savefig(f"{OUT}/render_{'flat' if FLAT else 'folded'}.png", bbox_inches="tight", facecolor="white")


# ------------------------------------------------------------------ (b) in a closed band
def ellipse_table(a, b, n=4000):
    t = np.linspace(0, 2 * math.pi, n + 1)
    P_ = np.stack([a * np.cos(t), b * np.sin(t)], 1)
    s = np.concatenate([[0], np.cumsum(np.linalg.norm(np.diff(P_, axis=0), axis=1))])
    return t, s


def fig_band(stretch=1.12):
    a, b = 50.0, 36.0                     # outer ellipse of the band (mm) ~ forearm with the stack inside
    t_tab, s_tab = ellipse_table(a, b)
    C = s_tab[-1]
    W = max(72.0, (min(YB, Y1) - max(YT, Y0)) + 12.0)   # band width along the arm

    def ring(s, v, d):
        """band coordinate s (along circumference), v (along arm), d (inward from band outer face)"""
        s = s % C
        t = np.interp(s, s_tab, t_tab)
        p = np.array([a * math.cos(t), b * math.sin(t)])
        tg = np.array([-a * math.sin(t), b * math.cos(t)]); tg /= np.linalg.norm(tg)
        n_out = np.array([tg[1], -tg[0]])
        q = p - d * n_out
        return np.array([q[0], q[1], v]), np.array([n_out[0], n_out[1], 0.0])

    sc = Scene(-75, 57)
    # cut away the part of the ring facing the camera so the inner side is visible
    hv = np.array([sc.view[0], sc.view[1]])
    tt = np.linspace(0, 2 * math.pi, 2000)
    nn = np.stack([b * np.cos(tt), a * np.sin(tt)], 1); nn /= np.linalg.norm(nn, axis=1)[:, None]
    s_cam = float(np.interp(tt[np.argmax(nn @ hv)], t_tab, s_tab))
    CUT = 55.0
    def cut(sv):
        dd = (sv - s_cam + C / 2) % C - C / 2
        return abs(dd) < CUT
    def lk(x, d):
        """layer-aware depth: ring position at the strip centre, then the layer order through the stack"""
        p_, n_ = ring(x, 0, 0)
        return float(p_ @ sc.view) + 10.0 * d * np.sign(-(n_ @ sc.view))
    # flex placement: islands spread by `stretch`, centred on the far side of the ring
    yc = (YT + YB) / 2
    comps = polys(board.intersection(box(X0 - 1, YT, X1 + 1, YB)))
    x_first = min(e["x"] for e in elec)
    span = (J1["x"] + 10 - x_first) * stretch
    s0 = (s_cam + C / 2) - span / 2      # flex centred on the far side
    def place(x):
        return s0 + (x - x_first) * stretch
    T_FLEX, T_SIL, T_EL = 1.4, 3.0, 3.8
    # band fabric (outer + inner face), with a 45 mm overlap for the hook-and-loop closure
    sv = np.arange(0, C + 45, 3.0)
    for s_a, s_b in zip(sv[:-1], sv[1:]):
        if cut((s_a + s_b) / 2): continue
        r = box(s_a, -W / 2, s_b, W / 2)
        ov = s_a >= C
        d_off = -1.2 if ov else 0.0
        fo = lambda x, y, d_off=d_off: ring(x, y, d_off)[0]
        no = lambda x, y: ring(x, y, 0)[1]
        ni = lambda x, y: -ring(x, y, 0)[1]
        fi = lambda x, y, d_off=d_off: ring(x, y, d_off + 1.0)[0]
        col_o = np.array([0.20, 0.22, 0.25]) if not ov else np.array([0.30, 0.32, 0.36])
        sc.add(r, fo, no, col_o, key=lambda x, y, d_off=d_off: lk(x, d_off))
        sc.add(r, fi, ni, np.array([0.33, 0.35, 0.38]), key=lambda x, y, d_off=d_off: lk(x, d_off + 1.0))
    # silicone skin over the electrode area (translucent)
    s_sil0, s_sil1 = place(x_first - 8), place(J1["x"] - 14)
    for s_a in np.arange(s_sil0, s_sil1, 3.0):
        if cut(s_a + 1.5): continue
        r = box(s_a, -(YB - YT) / 2 - 1, min(s_a + 3.0, s_sil1), (YB - YT) / 2 + 1)
        sc.add(r, lambda x, y: ring(x, y, T_SIL)[0], lambda x, y: -ring(x, y, 0)[1], np.array([0.93, 0.95, 0.93]), alpha=0.55, key=lambda x, y: lk(x, T_SIL))
    # flex front (islands/tabs/end slab), seen through the silicone
    for comp in comps:
        cx = min((e["x"] for e in elec), key=lambda ex: abs(ex - comp.centroid.x)) if comp.centroid.x < J1["x"] - 20 else comp.centroid.x
        shift = place(cx) - cx           # every piece of an island moves with its electrodes
        for tile0 in strips(comp, 0, np.arange(X0 - 1, X1 + 3, 2.5)):
          for tile in polys(tile0):          # a strip through the zigzag can be several pieces
            g = Polygon([(x + shift, y - yc) for x, y in tile.exterior.coords],
                        [[(x + shift, y - yc) for x, y in h.coords] for h in tile.interiors])
            if g.is_empty or cut(g.centroid.x): continue
            sc.add(g, lambda x, y: ring(x, y, T_FLEX)[0], lambda x, y: -ring(x, y, 0)[1], FLEX, key=lambda x, y: lk(x, T_FLEX))
    # electrodes, 8 mm, proud of the silicone
    for e in elec:
        cx = e["x"]; comp_shift = place(cx) - cx
        if cut(e["x"] + comp_shift): continue
        d = Point(e["x"] + comp_shift, e["y"] - yc).buffer(ER, quad_segs=10)
        sc.add(d, lambda x, y: ring(x, y, T_EL)[0], lambda x, y: -ring(x, y, 0)[1], GOLD, ec=(0.45, 0.3, 0.05), lw=0.3, key=lambda x, y: lk(x, T_EL))
    # hook-and-loop patch on the overlap
    if not cut(C + 22): sc.add(box(C + 2, -W / 2 + 4, C + 43, W / 2 - 4), lambda x, y: ring(x, y, -1.25)[0], lambda x, y: ring(x, y, 0)[1], np.array([0.55, 0.57, 0.6]), key=lambda x, y: lk(x, -1.3))
    fig, ax = plt.subplots(figsize=(10, 9), dpi=170)
    sc.draw(ax)
    ax.set_title(f"{len(elec)}-electrode flex inside the closed band, front cut away (inside: silicone + raised %d mm electrodes; outside: elastic band)" % (2 * ER) + "", fontsize=10, loc="left")
    fig.savefig(f"{OUT}/render_band.png", bbox_inches="tight", facecolor="white")


if __name__ == "__main__":
    fig_folded()
    fig_band()
    print("ok")
