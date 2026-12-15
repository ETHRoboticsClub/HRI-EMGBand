"""
gen_chevron.py - 56-channel chevron EMG flex with photo-style loop bridges, all traces
flowing to one end (right), max band length 230 mm.

    pip install shapely ezdxf matplotlib
    python gen_chevron.py            -> out_chevron/ (geometry.json, outline.dxf, stiffener.dxf, preview.png)

geometry.json has the same format as gen_geometry.py, so apply_in_kicad.py loads it unchanged
(point GEOM at out_chevron/geometry.json).

Coordinates: KiCad millimetres, x right, y DOWN.

Layout
  * 14 islands ("chevrons"), 4 electrodes each, rows 1 and 3 shifted half a pitch -> zigzag
  * each island = 4 pad discs joined by narrow necks (stiffened), plus a tab above row 1 and
    below row 4
  * bridges = single hairpin loops ("keyholes" in the photo), on 4 levels:
        top    (between the row-1 tabs)      carries row-1 channels
        m1     (between the row 1-2 necks)   carries row-2 channels
        m3     (between the row 3-4 necks)   carries row-3 channels
        bottom (between the row-4 tabs)      carries row-4 channels
    each bridge carries all channels of its row from the islands to its left, so the
    bridge after island k carries k traces
  * island 14 is merged into a "collector" that runs to the right edge; a tail hangs below it
"""
import json, math, os
from shapely.geometry import LineString, Point, Polygon, box
from shapely.ops import unary_union

P = dict(
    N_COLS=14,
    PITCH=15.0,          # same-row pitch around the arm
    ROW_PITCH=24.0,      # row pitch along the arm (sketch had 8; loops between rows need room)
    PAD_R=5.0,           # island disc around each electrode (7.5 mm pad + via + edge)
    NECK_HW=2.25,        # half-width of the necks between electrodes
    TAB_HW=2.25,         # half-width of the tabs above row 1 / below row 4
    TRACE_W=0.1,
    TRACE_PITCH=0.2,     # 0.1 trace + 0.1 gap
    EDGE=0.32,           # copper to flex edge (fab rule 0.3 + margin)
    LOOP_r=2.0,          # bend radius at the foot of each loop
    LEAD=0.3,
    SLOT=0.5,            # minimum laser-cut gap between separate pieces of flex
    TOP_H=5.0,           # straight leg length of the top/bottom loops
    MID_HMAX=8.0,        # largest leg length tried for the between-row loops
    OWN_U=1.85,          # where own traces run inside a neck (from its centreline)
    VIA_OFF=4.4,         # via offset from electrode centre (matches the footprint)
    MAX_LEN=230.0,       # band length limit
    TAIL_W=40.0, TAIL_L=25.0,   # 2x28 1.27 mm header is ~36 mm long
    ORIGIN=(40.0, 60.0),
    ARC_STEP=2.0,
    STIFF_INSET=0.3,
)
def ch(n): return f"CH{n:02d}"

# ------------------------------------------------------------------ path helpers
def pt(c, r, a):
    return (c[0] + r * math.cos(math.radians(a)), c[1] + r * math.sin(math.radians(a)))

def offset_pieces(pcs, d):
    out = []
    for pc in pcs:
        if pc[0] == "L":
            (xa, ya), (xb, yb) = pc[1], pc[2]
            tx, ty = xb - xa, yb - ya
            n = math.hypot(tx, ty); nx, ny = -ty / n, tx / n
            out.append(("L", (xa + d * nx, ya + d * ny), (xb + d * nx, yb + d * ny)))
        else:
            _, c, r, a0, a1 = pc
            s = pt(c, r, a0)
            sg = 1 if a1 > a0 else -1
            tx, ty = -math.sin(math.radians(a0)) * sg, math.cos(math.radians(a0)) * sg
            nx, ny = -ty, tx
            left = ((c[0] - s[0]) * nx + (c[1] - s[1]) * ny) > 0
            out.append(("A", c, r - d if left else r + d, a0, a1))
    return out

def sample(pcs, step):
    pts = []
    for pc in pcs:
        if pc[0] == "L":
            pts += [pc[1], pc[2]]
        else:
            _, c, r, a0, a1 = pc
            n = max(2, int(abs(a1 - a0) / step) + 1)
            pts += [pt(c, r, a0 + (a1 - a0) * k / (n - 1)) for k in range(n)]
    return pts

def hairpin(g, r, h, sig, lead):
    """local frame: start (0,0) heading +u, end (g,0) heading +u, loop rises toward sig*s"""
    R = (g - 2 * lead - 2 * r) / 2
    pcs = [("L", (0, 0), (lead, 0))]
    x = lead
    if sig > 0:
        pcs += [("A", (x, r), r, -90, 0), ("L", (x + r, r), (x + r, r + h)),
                ("A", (x + r + R, r + h), R, 180, 0), ("L", (x + r + 2 * R, r + h), (x + r + 2 * R, r)),
                ("A", (x + 2 * r + 2 * R, r), r, 180, 270)]
    else:
        pcs += [("A", (x, -r), r, 90, 0), ("L", (x + r, -r), (x + r, -r - h)),
                ("A", (x + r + R, -r - h), R, 180, 360), ("L", (x + r + 2 * R, -r - h), (x + r + 2 * R, -r)),
                ("A", (x + 2 * r + 2 * R, -r), r, 180, 90)]
    pcs.append(("L", (g - lead, 0), (g, 0)))
    pcs = [q for q in pcs if not (q[0] == "L" and math.hypot(q[1][0] - q[2][0], q[1][1] - q[2][1]) < 1e-9)]
    return pcs, R

def to_global(pcs, A, U, S):
    T = lambda q: (A[0] + q[0] * U[0] + q[1] * S[0], A[1] + q[0] * U[1] + q[1] * S[1])
    out = []
    for pc in pcs:
        if pc[0] == "L":
            out.append(("GL", T(pc[1]), T(pc[2])))
        else:
            _, c, r, a0, a1 = pc
            out.append(("GA", T(pt(c, r, a0)), T(pt(c, r, (a0 + a1) / 2)), T(pt(c, r, a1))))
    return out, T

def rnd(q): return (round(q[0], 4), round(q[1], 4))

# ------------------------------------------------------------------ build
def build(p=P):
    ox, oy = p["ORIGIN"]
    Pt, DY, N = p["PITCH"], p["ROW_PITCH"], p["N_COLS"]
    TP, EDGE = p["TRACE_PITCH"], p["EDGE"]
    Wr = lambda n: (n - 1) * TP + p["TRACE_W"] + 2 * EDGE
    offs = lambda n: [(i - (n - 1) / 2) * TP for i in range(n)]
    loop_ext = p["LOOP_r"] + p["TOP_H"] + 2 * p["LOOP_r"] + Wr(N) / 2 + 3

    x0 = ox + p["PAD_R"]
    y0 = oy + loop_ext + 6                      # row-1 centre
    def E(k, r):                                # island k = 1..N, row r = 0..3
        return (x0 + (k - 1) * Pt + (Pt / 2 if r % 2 == 0 else 0), y0 + r * DY)
    x_max = ox + p["MAX_LEN"]

    islands = {}
    for k in range(1, N + 1):
        pts = [E(k, r) for r in range(4)]
        g = unary_union([Point(q).buffer(p["PAD_R"], resolution=32) for q in pts] +
                        [LineString([pts[i], pts[i + 1]]).buffer(p["NECK_HW"], cap_style=2) for i in range(3)])
        islands[k] = g

    tracks, ribbons, footprints = [], [], []
    def add_pieces(gp, net):
        for q in gp:
            if q[0] == "GL":
                tracks.append({"type": "line", "start": rnd(q[1]), "end": rnd(q[2]), "net": net})
            else:
                tracks.append({"type": "arc", "start": rnd(q[1]), "mid": rnd(q[2]), "end": rnd(q[3]), "net": net})
    def seg(a, b, net):
        if math.hypot(a[0] - b[0], a[1] - b[1]) > 1e-6:
            tracks.append({"type": "line", "start": rnd(a), "end": rnd(b), "net": net})

    # ---------------- top and bottom levels (tabs)
    tabs = []
    level_ext = {}
    for level, row, sgn in (("top", 0, -1), ("bottom", 3, +1)):
        # bundle line for bridge k: y_b(k); traces keep absolute positions, newest added nearest the pad
        y_base = E(1, row)[1] + sgn * (p["PAD_R"] + 1.0)
        def yb(k):  # centre of a k-trace bundle
            return y_base + sgn * ((N - 1) * TP / 2 + EDGE) - sgn * (k - 1) * TP / 2 + sgn * ((N - k) * 0)
        # simpler: trace j (j=1 oldest) sits at y_base + sgn*(EDGE + (N - j)*TP) ... compute explicit
        def ytr(j):  # absolute y of island j's trace on this level
            return y_base + sgn * (EDGE + p["TRACE_W"] / 2 + (N - j) * TP)
        S = (0, sgn)                      # local +s points outward (away from the band)
        U = (1, 0)
        tab_out = y_base + sgn * (EDGE * 2 + p["TRACE_W"] + (N - 1) * TP + 0.6)
        for k in range(1, N + 1):
            xc, yc = E(k, row)
            tabs.append(box(xc - p["TAB_HW"], min(yc, tab_out), xc + p["TAB_HW"], max(yc, tab_out)))
            # own trace: via -> straight out to its lane, then right to the tab edge
            net = ch(4 * (k - 1) + row + 1)
            via = (xc, yc + sgn * p["VIA_OFF"])
            seg(via, (xc, ytr(k)), net)
            seg((xc, ytr(k)), (xc + p["TAB_HW"], ytr(k)), net)
            # older traces cross this tab straight
            for j in range(1, k):
                seg((xc - p["TAB_HW"], ytr(j)), (xc + p["TAB_HW"], ytr(j)), ch(4 * (j - 1) + row + 1))
            if k == N:
                continue
            # bridge k -> k+1, carries islands 1..k
            n = k
            ys = [ytr(j) for j in range(1, k + 1)]
            yc_b = (max(ys) + min(ys)) / 2
            A = (xc + p["TAB_HW"], yc_b)
            g = Pt - 2 * p["TAB_HW"]
            pcs, R = hairpin(g, p["LOOP_r"], p["TOP_H"], +1, p["LEAD"])
            cl, T = to_global(pcs, A, U, S)
            line = LineString([T(q) for q in sample(pcs, p["ARC_STEP"])])
            ribbons.append(line.buffer(Wr(n) / 2, cap_style=2, join_style=1, resolution=24))
            for j in range(1, k + 1):
                d = (ytr(j) - yc_b) * sgn          # offset along +S
                gp, _ = to_global(offset_pieces(pcs, d), A, U, S)
                add_pieces(gp, ch(4 * (j - 1) + row + 1))
        level_ext[level] = tab_out

    # ---------------- between-row levels (necks)
    mid_report = []
    for level, (ra, rb), own_row in (("m1", (0, 1), 1), ("m3", (2, 3), 2)):
        Ea1, Eb1 = E(1, ra), E(1, rb)
        L = math.hypot(Eb1[0] - Ea1[0], Eb1[1] - Ea1[1])
        d = ((Eb1[0] - Ea1[0]) / L, (Eb1[1] - Ea1[1]) / L)       # along the neck, toward row b
        n_ = (d[1], -d[0])                                         # across, toward island k+1
        sA = Pt * d[0] / 2
        sB = -sA
        gap = Pt * n_[0] - 2 * p["NECK_HW"]
        straight = L / 2 - p["PAD_R"]
        def G(k, u, s):
            M = ((E(k, ra)[0] + E(k, rb)[0]) / 2, (E(k, ra)[1] + E(k, rb)[1]) / 2)
            return (M[0] + u * n_[0] + s * d[0], M[1] + u * n_[1] + s * d[1])
        own_first = (own_row == ra)        # own trace joins at the -s side (row a) or +s side (row b)
        def order(k):  # list of islands in the bundle after island k, sorted by s ascending
            # newest trace always joins on the same side, so existing order is preserved
            return list(range(k, 0, -1)) if own_first else list(range(1, k + 1))
        for k in range(1, N + 1):
            net_of = lambda j: ch(4 * (j - 1) + own_row + 1)
            ordk = order(k)
            n = len(ordk)
            o_out = offs(n)
            s_out = {j: sA + o_out[i] for i, j in enumerate(ordk)}
            # incoming (from bridge k-1)
            if k > 1:
                ordp = order(k - 1)
                o_in = offs(len(ordp))
                s_in = {j: sB + o_in[i] for i, j in enumerate(ordp)}
                for i, j in enumerate(sorted(ordp, key=lambda q: s_in[q])):
                    ui = -p["NECK_HW"] + 0.65 + i * TP
                    a, b = G(k, -p["NECK_HW"], s_in[j]), G(k, ui, s_in[j])
                    c, e = G(k, ui, s_out[j]), G(k, p["NECK_HW"], s_out[j])
                    seg(a, b, net_of(j)); seg(b, c, net_of(j)); seg(c, e, net_of(j))
            # own trace from its via
            ek = E(k, own_row)
            via = (ek[0], ek[1] + (p["VIA_OFF"] if own_row == ra else -p["VIA_OFF"]))
            M = ((E(k, ra)[0] + E(k, rb)[0]) / 2, (E(k, ra)[1] + E(k, rb)[1]) / 2)
            uv = (via[0] - M[0]) * n_[0] + (via[1] - M[1]) * n_[1]
            sv = (via[0] - M[0]) * d[0] + (via[1] - M[1]) * d[1]
            seg(via, G(k, p["OWN_U"], sv), net_of(k))
            seg(G(k, p["OWN_U"], sv), G(k, p["OWN_U"], s_out[k]), net_of(k))
            seg(G(k, p["OWN_U"], s_out[k]), G(k, p["NECK_HW"], s_out[k]), net_of(k))
            if k == N:
                for j in ordk:   # stubs into the collector
                    seg(G(k, p["NECK_HW"], s_out[j]), G(k, p["NECK_HW"] + 2.0, s_out[j]), net_of(j))
                continue
            # bridge: fit the tallest loop that clears the neighbouring pads
            A = G(k, p["NECK_HW"], sA)
            obst = unary_union([islands[q] for q in (k, k + 1) if q in islands] +
                               ([islands[k - 1]] if k > 1 else []) + ([islands[k + 2]] if k + 2 <= N else []))
            best = None
            for sig in (+1, -1):
                h = p["MID_HMAX"]
                while h >= -1e-9:
                    pcs, R = hairpin(gap, p["LOOP_r"], h, sig, p["LEAD"])
                    pl = LineString([to_global([("L", q, q)], A, n_, d)[1](q) for q in sample(pcs, p["ARC_STEP"])])
                    rib = pl.buffer(Wr(n) / 2, cap_style=2, join_style=1, resolution=16)
                    test = rib.difference(Point(A).buffer(Wr(n) / 2 + 0.8)).difference(
                        Point(G(k + 1, -p["NECK_HW"], sB)).buffer(Wr(n) / 2 + 0.8))
                    if not test.intersects(obst.buffer(p["SLOT"])):
                        if best is None or h > best[0]:
                            best = (h, sig, pcs, rib)
                        break
                    h -= 0.25
            if best is None:
                raise SystemExit(f"{level}: no loop fits after island {k}; increase ROW_PITCH")
            h, sig, pcs, rib = best
            mid_report.append(round(h, 2))
            ribbons.append(rib)
            for j in ordk:
                gp, _ = to_global(offset_pieces(pcs, s_out[j] - sA), A, n_, d)
                add_pieces(gp, net_of(j))

    # ---------------- collector at the right end + tail
    y_t, y_b = level_ext["top"], level_ext["bottom"]
    # left envelope of the last island, sampled row by row, closed off to the right edge
    isl = islands[N]
    env = []
    y = isl.bounds[1]
    while y <= isl.bounds[3]:
        hit = isl.intersection(LineString([(isl.bounds[0] - 1, y), (x_max + 1, y)]))
        if not hit.is_empty:
            env.append((hit.bounds[0], y))
        y += 0.25
    xt = E(N, 0)[0] - p["TAB_HW"]; xb = E(N, 3)[0] - p["TAB_HW"]
    poly = [(x_max, y_t), (xt, y_t)] + [(min(q[0], xt) if q[1] < E(N, 0)[1] else q[0], q[1]) for q in env] + [(xb, y_b), (x_max, y_b)]
    coll_parts = [isl, Polygon(poly).buffer(0)]
    collector = unary_union(coll_parts)
    # tail hangs below everything at the right end
    bottom_extent = max(r.bounds[3] for r in ribbons)
    tail = box(x_max - p["TAIL_W"], y_b - 0.01, x_max, bottom_extent + 1 + p["TAIL_L"])
    tail_stem = box(x_max - p["TAIL_W"], y_b - 0.01, x_max, bottom_extent + 1)
    # keep the tail clear of the last bottom loops
    clear = unary_union([r for r in ribbons if r.bounds[3] > y_b]).buffer(p["SLOT"])
    tail = tail.difference(clear)
    tail = max(tail.geoms, key=lambda g: g.area) if tail.geom_type != "Polygon" else tail

    shapes = list(islands.values()) + tabs + ribbons + [collector, tail]
    board = unary_union(shapes)
    board = board.buffer(0.2, join_style=1).buffer(-0.2, join_style=1)
    board = board.simplify(0.01, preserve_topology=True)     # 10 um: keeps KiCad fast

    stiff = unary_union(list(islands.values()) + tabs + [collector,
                        box(x_max - p["TAIL_W"], tail.bounds[3] - 8, x_max, tail.bounds[3])])
    stiff = stiff.intersection(board).buffer(-p["STIFF_INSET"], join_style=2)

    for kk in range(1, N + 1):
        for r in range(4):
            q = E(kk, r)
            footprints.append({"ref": f"E{4 * (kk - 1) + r + 1}", "x": round(q[0], 4), "y": round(q[1], 4),
                               "rot": 0 if r < 2 else 180})
    footprints.append({"ref": "J1", "x": round(x_max - p["TAIL_W"] / 2, 4), "y": round(tail.bounds[3] - 4, 4), "rot": 180})

    info = dict(width=round(board.bounds[2] - board.bounds[0], 2), height=round(board.bounds[3] - board.bounds[1], 2),
                electrode_area_height=round(3 * DY + 2 * p["PAD_R"], 1),
                mid_loop_leg_min=min(mid_report), mid_loop_leg_max=max(mid_report),
                max_bundle_width=round(Wr(N - 1), 2), n_tracks=len(tracks),
                islands_gap=round(min(islands[i].distance(islands[i + 1]) for i in range(1, N)), 2))
    return board, stiff, footprints, tracks, info, ribbons

def rings(geom):
    polys = [geom] if geom.geom_type == "Polygon" else list(geom.geoms)
    out = []
    for poly in polys:
        out.append([rnd(q) for q in poly.exterior.coords])
        for h in poly.interiors:
            out.append([rnd(q) for q in h.coords])
    return out

def main():
    here = os.path.dirname(os.path.abspath(__file__))
    out = os.path.join(here, "out_chevron"); os.makedirs(out, exist_ok=True)
    board, stiff, fps, tracks, info, _ = build()
    # sanity check: some shapely/numpy builds print "invalid value encountered" warnings;
    # they are harmless as long as the geometry below is valid and has no NaN coordinates
    bad = [k for t in tracks for k in ("start", "mid", "end") if k in t and not all(map(math.isfinite, t[k]))]
    ok = board.is_valid and not bad and all(math.isfinite(v) for v in board.bounds)
    print("geometry check:", "OK" if ok else "PROBLEM - send me this output", "| tracks:", len(tracks))
    if not ok:
        raise SystemExit(1)
    data = {"params": P, "info": info, "outline_rings": rings(board), "holes": [],
            "stiffener_polys": [[rnd(q) for q in g.exterior.coords] for g in ([stiff] if stiff.geom_type == "Polygon" else stiff.geoms)],
            "footprints": fps, "tracks": tracks, "track_width": P["TRACE_W"], "track_layer": "B.Cu"}
    json.dump(data, open(os.path.join(out, "geometry.json"), "w"))
    try:
        import ezdxf
    except ImportError:
        print("ezdxf not installed: skipping outline.dxf / stiffener.dxf (geometry.json is written)")
        ezdxf = None
    for name, rs in ((("outline.dxf", data["outline_rings"]), ("stiffener.dxf", data["stiffener_polys"])) if ezdxf else ()):
        doc = ezdxf.new(units=4); msp = doc.modelspace()
        for ring in rs:
            msp.add_lwpolyline([(x, -y) for x, y in ring], close=True)
        doc.saveas(os.path.join(out, name))
    try:
        import matplotlib; matplotlib.use("Agg")
    except ImportError:
        print("matplotlib not installed: skipping preview.png"); print(json.dumps(info, indent=1)); return
    import matplotlib.pyplot as plt
    from matplotlib.patches import Polygon as MP, Circle
    fig, ax = plt.subplots(figsize=(14, 9), dpi=150)
    for poly in ([board] if board.geom_type == "Polygon" else board.geoms):
        ax.add_patch(MP(list(poly.exterior.coords), fc="#E8B04A", ec="#8A5A1A", lw=0.3))
        for h in poly.interiors:
            ax.add_patch(MP(list(h.coords), fc="white", ec="#8A5A1A", lw=0.3))
    for g in ([stiff] if stiff.geom_type == "Polygon" else stiff.geoms):
        ax.add_patch(MP(list(g.exterior.coords), fc="#8A5A1A", alpha=0.25, ec="#3A2408", lw=0.4, ls="--"))
    for t in tracks:
        if t["type"] == "line":
            ax.plot([t["start"][0], t["end"][0]], [t["start"][1], t["end"][1]], color="#6E3A08", lw=0.2)
        else:
            ax.plot([t["start"][0], t["mid"][0], t["end"][0]], [t["start"][1], t["mid"][1], t["end"][1]], color="#6E3A08", lw=0.2)
    for f in fps:
        if f["ref"].startswith("E"):
            ax.add_patch(Circle((f["x"], f["y"]), 4.0, fc="#F2C66D", ec="#5A3A10", lw=0.4))
    ax.set_aspect("equal"); ax.invert_yaxis(); ax.autoscale_view(); ax.axis("off")
    ax.set_title(f"56-ch chevron flex: {info['width']} x {info['height']} mm", fontsize=9)
    fig.savefig(os.path.join(out, "preview.png"), bbox_inches="tight")
    print(json.dumps(info, indent=1))

if __name__ == "__main__":
    main()
