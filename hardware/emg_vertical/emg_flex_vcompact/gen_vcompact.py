"""
gen_vcompact.py - 36-electrode flex, STRAIGHT vertical islands, compact (nothing folds),
Molex 505066-4222 receptacle (J1) on the back of a small collector at the right end.

    python gen_vcompact.py        -> out_vcompact/ (geometry.json, outline.dxf, stiffener.dxf, preview.png,
                                                    J1_pin_table.csv, bipolar_pairs.csv)

Load in KiCad 10 with the teammate's apply_in_kicad.py:  GEOM = r".../out_vcompact/geometry.json"

Layout (KiCad mm, x right, y down)
  * 9 islands x 4 electrodes, 20 mm centre-to-centre both along the arm (rings) and around it (relaxed),
    i.e. 1 cm edge-to-edge with 10 mm discs. Column 5 = BIAS (its 4 electrodes are joined on the island).
  * every island has a stiffened tab above and below (2 sewing holes each); rings 1+2 leave through the
    top tab, rings 3+4 through the bottom tab. One hairpin per gap per side carries the whole bundle.
  * all traces on B.Cu, 0.1 mm wide at 0.2 mm pitch, no extra vias (only the via in each electrode footprint)
  * J1 sits on the BACK of the collector, long axis along the arm, pin 1/2 end toward ring 1 (top).
    Odd row (chip B) faces the islands and is reached directly on B.Cu; the even row (chip A) and BIAS
    are reached on F.Cu through 0.15/0.35 mm vias placed between the two connector rows, so the flex
    ends 1.7 mm past J1 and does not cover the ExG board's ADS1298 / stacking-connector side.
  * ExG board placement (pin n on pin n): J24 face-down on J1, J24's pin-1 end toward ring 1,
    the ExG break-off edge facing the islands, the ExG body hanging off the end of the flex.
    The ExG break-off part must be removed (also needed for fully differential channels).
"""
import csv, json, math, os
from shapely.geometry import LineString, Point, Polygon, box
from shapely.ops import unary_union
from shapely import affinity
from gen_chevron import hairpin, offset_pieces, sample, to_global, rnd, rings

P = dict(
    N_COLS=9, N_ROWS=4, PITCH=20.0, ROW_PITCH=20.0,
    COLUMNS=["E", "E", "E", "E", "BIAS", "E", "E", "E", "E"],
    ISLAND_R=6.0,            # island half-width (10 mm disc + 1 mm)
    VIA_OFF=5.4,             # electrode footprint: via 5.4 mm from the pad centre
    ELECTRODE_D=10.0,
    HOP_DX=0.8,              # second trace of an island runs 0.8 mm beside the first
    TAB_HW=4.5,              # tabs are 9 mm wide
    HOLE_D=1.2, HOLE_DX=3.3, HOLE_Y=1.6,   # sewing holes: +-3.3 mm from the tab centre, 1.6 mm beyond the island end
    TRACE_W=0.1, TRACE_PITCH=0.2, EDGE=0.32,
    LOOP_r=2.5, LOOP_H=5.0, LEAD=0.3,      # hairpin: foot radius, straight leg length
    ARC_STEP=2.0, STIFF_INSET=0.3,
    J1_PITCH=0.35, J1_ROW=0.95,            # Molex 505066-4222: 0.35 mm pitch, rows 1.9 mm apart
    VIA_DRILL=0.15, VIA_PAD=0.35, VIA_PITCH=0.5,   # JLCPCB regular minimum via
    DIRECT_PITCH=0.5,      # direct (odd-row) columns also 0.5 mm apart, so every column can take a tap via
    TAB=True,              # break-off test tabs above and below the collector strip
    BIAS_JUMPER=True,      # JP1 (3-pad solder jumper, open) + R1 330k on the back, beside the strip:
                           #   bridge 2-1: BIAS -> J1 pin 4 (BIAS_PASSIVE);  bridge 2-3: BIAS -> R1 -> J1 pin 9 (RLDOUT)
    TAB_PAD=(1.6, 2.6), TAB_PAD_PITCH=2.0, TAB_NECK=3.0, TAB_GAP_MEANDER=1.5,
    ORIGIN=(40.0, 40.0),
    OUT_DIR="out_vcompact",
)

# J1 pin -> net. Even row = ADS chip A, odd row = chip B. P = ring 1/3, N = ring 2/4.
PIN_MAP = {
    # odd row (chip B), reached directly
    13: "E1", 11: "E2", 17: "E5", 15: "E6", 21: "E9", 19: "E10", 25: "E13", 23: "E14",
    41: "E3", 39: "E4", 37: "E7", 35: "E8", 33: "E11", 31: "E12", 29: "E15", 27: "E16",
    # even row (chip A), reached through the vias between the rows
    26: "E17", 24: "E18", 22: "E21", 20: "E22", 18: "E25", 16: "E26", 14: "E29", 12: "E30",
    42: "E19", 40: "E20", 38: "E23", 36: "E24", 34: "E27", 32: "E28", 30: "E31", 28: "E32",
    9: "BIAS",
}
EXG = {n: ("A_IN%d%s" % ((42 - n) // 4 + 1, "P" if (42 - n) % 4 == 0 else "N")) for n in range(12, 43, 2)}
EXG.update({n: ("B_IN%d%s" % ((n - 11) // 4 + 1, "P" if (n - 11) % 4 == 2 else "N")) for n in range(11, 42, 2)})
EXG[9] = "RLDOUT"
EXG[4] = "BIAS"


def net_of(k, r):
    """island k (1..9), row r (0..3) -> net name, same rule as apply_in_kicad.wanted_net"""
    cols = P["COLUMNS"]
    if cols[k - 1] != "E":
        return cols[k - 1]
    sig_col = sum(1 for c in cols[:k - 1] if c == "E")
    return "E%d" % (sig_col * 4 + r + 1)


def build(p=P):
    ox, oy = p["ORIGIN"]
    N, PT, DY, IR = p["N_COLS"], p["PITCH"], p["ROW_PITCH"], p["ISLAND_R"]
    TW, TP, EDGE, THW, VO, HD = p["TRACE_W"], p["TRACE_PITCH"], p["EDGE"], p["TAB_HW"], p["VIA_OFF"], p["HOP_DX"]
    cols = p["COLUMNS"]

    # ---- lane order per side (outer -> inner). Rule: of an island's two traces, the one whose vertical
    #      run is further LEFT takes the OUTER lane. Columns 1-4 put the second trace left (hs=-1),
    #      columns 6-9 right (hs=+1); that makes the J1 pin order come out without crossings.
    hs = {k: -1 for k in range(1, N + 1)}
    lanes = {"top": [], "bot": []}
    own = {"top": {}, "bot": {}}     # k -> list of (net, kind) where kind = "near" (row next to the tab) / "far"
    for k in range(1, N + 1):
        if cols[k - 1] != "E":
            lanes["top"].append(cols[k - 1])
            own["top"][k] = [(cols[k - 1], "bias")]
            own["bot"][k] = []
            continue
        near_t, far_t = net_of(k, 0), net_of(k, 1)      # ring 1 next to the top tab, ring 2 further in
        near_b, far_b = net_of(k, 3), net_of(k, 2)      # ring 4 next to the bottom tab, ring 3 further in
        # the far row's trace runs at x = xt + hs*HD, the near row's at x = xt
        lanes["top"] += [far_t, near_t] if hs[k] < 0 else [near_t, far_t]
        lanes["bot"] += [far_b, near_b] if hs[k] < 0 else [near_b, far_b]
        own["top"][k] = [(near_t, "near"), (far_t, "far")]
        own["bot"][k] = [(near_b, "near"), (far_b, "far")]
    nmax = max(len(lanes["top"]), len(lanes["bot"]))
    Wr = (nmax - 1) * TP + TW + 2 * EDGE                  # every ribbon is as wide as the fullest bundle

    x0 = ox + IR
    rise = p["LOOP_r"] + p["LOOP_H"] + (PT - 2 * THW - 2 * p["LEAD"] - 2 * p["LOOP_r"]) / 2 + Wr / 2
    y_in_off = IR + p["HOLE_Y"] + p["HOLE_D"] / 2 + 0.45     # island centre-line end -> inner edge of the bundle
    y0 = oy + rise + Wr + y_in_off + 1
    E = lambda k, r: (x0 + (k - 1) * PT, y0 + r * DY)

    tracks, holes, tabs, ribbons, fps = [], [], [], [], []
    vias = []
    def seg(a, b, net, layer="B.Cu"):
        if math.hypot(a[0] - b[0], a[1] - b[1]) > 1e-6:
            tracks.append({"type": "line", "start": rnd(a), "end": rnd(b), "net": net, "layer": layer})
    def via(q, net):
        vias.append({"x": rnd(q)[0], "y": rnd(q)[1], "net": net})
    def add_pieces(gp, net):
        for q in gp:
            if q[0] == "GL":
                seg(q[1], q[2], net)
            else:
                tracks.append({"type": "arc", "start": rnd(q[1]), "mid": rnd(q[2]), "end": rnd(q[3]), "net": net, "layer": "B.Cu"})

    islands = {k: LineString([E(k, 0), E(k, 3)]).buffer(IR, cap_style=1, quad_segs=24) for k in range(1, N + 1)}
    lane_y = {}
    for side, sgn, r_near, r_far in (("top", -1, 0, 1), ("bot", +1, 3, 2)):
        L = lanes[side]
        y_end = E(1, r_near)[1] + sgn * IR                         # island end on this side
        y_inner = E(1, r_near)[1] + sgn * y_in_off                 # inner edge of the bundle
        n = len(L)
        ly = {net: y_inner + sgn * (EDGE + TW / 2 + (n - 1 - i) * TP) for i, net in enumerate(L)}
        lane_y[side] = ly
        y_outer = y_inner + sgn * Wr
        y_c = (y_inner + y_outer) / 2
        y_hole = y_end + sgn * p["HOLE_Y"]
        for k in range(1, N + 1):
            xt = E(k, r_near)[0]
            tabs.append(box(xt - THW, min(y_end - sgn * 2.5, y_outer), xt + THW, max(y_end - sgn * 2.5, y_outer)))
            holes += [(xt - p["HOLE_DX"], y_hole), (xt + p["HOLE_DX"], y_hole)]
            # own traces: from the electrode vias out to their lanes, then right to the tab edge
            for net, kind in own[side][k]:
                if kind == "near":
                    v = (xt, E(k, r_near)[1] + sgn * VO)
                    seg(v, (xt, ly[net]), net); seg((xt, ly[net]), (xt + THW, ly[net]), net)
                elif kind == "far":
                    v = (xt, E(k, r_far)[1] + sgn * VO)
                    xh = xt + hs[k] * HD
                    a = (xt, E(k, r_near)[1] + sgn * (VO - 2.0))           # pass the near via 0.8 mm aside
                    b = (xh, E(k, r_near)[1] + sgn * (VO - 2.0 + HD))
                    seg(v, a, net); seg(a, b, net); seg(b, (xh, ly[net]), net); seg((xh, ly[net]), (xt + THW, ly[net]), net)
                else:   # bias: one run from the ring-4 via joins all 4 electrode vias, then out to the lane
                    v_bot = (xt, E(k, 3)[1] + VO)
                    seg(v_bot, (xt, ly[net]), net); seg((xt, ly[net]), (xt + THW, ly[net]), net)
            # traces of earlier islands cross the tab straight
            done = [n_ for j in range(1, k) for n_, _ in own[side][j]]
            for net in done:
                seg((xt - THW, ly[net]), (xt + THW, ly[net]), net)
            if k == N:
                continue
            # one hairpin to the next tab, carrying everything so far
            g = PT - 2 * THW
            pcs, _ = hairpin(g, p["LOOP_r"], p["LOOP_H"], +1, p["LEAD"])
            A, U, S = (xt + THW, y_c), (1, 0), (0, sgn)
            cl, T = to_global(pcs, A, U, S)
            ribbons.append(LineString([T(q) for q in sample(pcs, p["ARC_STEP"])]).buffer(Wr / 2, cap_style=2, join_style=1, quad_segs=24))
            for net in done + [n_ for n_, _ in own[side][k]]:
                gp, _ = to_global(offset_pieces(pcs, (ly[net] - y_c) * sgn), A, U, S)
                add_pieces(gp, net)

    # ---- collector + J1 (back side). Pin n at y = jy - (10 - (n-1)//2) * pitch -> pin 1/2 end toward ring 1.
    #      Odd row at jx - ROW (toward the islands), even row at jx + ROW.
    xt9 = E(N, 0)[0]
    jy = (E(N, 0)[1] + E(N, 3)[1]) / 2
    VP = p["VIA_PITCH"]
    is_direct = lambda net: PIN_MAP_INV[net] % 2 == 1 and net != "BIAS"     # odd pads, reached on B.Cu
    groups = {s_: ([n_ for n_ in lanes[s_] if is_direct(n_)], [n_ for n_ in lanes[s_] if not is_direct(n_)]) for s_ in ("top", "bot")}
    n_via = max(len(groups[s_][1]) for s_ in groups)
    n_dir = max(len(groups[s_][0]) for s_ in groups)
    pad_half = 0.4064 / 2
    xV0 = xt9 + IR + 0.7                                   # via columns (inner lanes) ...
    DP = p["DIRECT_PITCH"]
    xD0 = xV0 + (n_via - 1) * VP + 0.5                     # ... then the direct columns (outer lanes)
    jx = xD0 + (n_dir - 1) * DP + 0.5 + pad_half + p["J1_ROW"]
    x_cols_end = xD0 + (n_dir - 1) * DP + (p["VIA_PAD"] / 2 if p["TAB"] else TW / 2) + EDGE
    JPR = p["BIAS_JUMPER"]
    if JPR:
        x_last = xD0 + (n_dir - 1) * DP
        x_cols_end += 0.6
        X0 = x_cols_end                                     # left edge of the jumper bump
        x_pv = x_last + 0.5                                 # F.Cu riser for the passive bias line
        y_jp = jy - 14.5                                    # JP1 row (outside the ExG footprint: y < jy - 10.9)
        jp_pad = {"1": (X0 + 4.1, y_jp), "2": (X0 + 2.8, y_jp), "3": (X0 + 1.5, y_jp)}
        r_pad = {"1": (X0 + 1.5, y_jp - 4.3375), "2": (X0 + 1.5, y_jp - 2.4875)}     # 1 = RLDOUT, 2 = DRL_R
        y_b, y_r, y_p = jy - 20.5, jy - 19.7, jy - 12.6
    x_end = jx + p["J1_ROW"] + pad_half + EDGE + 0.2
    pos = lambda n: (n - 1) // 2
    pad_xy = lambda n: (jx + (-p["J1_ROW"] if n % 2 else p["J1_ROW"]), jy - (10 - pos(n)) * p["J1_PITCH"])
    mid_x = lambda n: jx + (-0.215 if pos(n) % 2 else 0.235)      # between-row via, staggered in two columns

    x_tab_end = xt9 + THW
    col_pos = {}
    col_x_of = {"top": {}, "bot": {}}            # net -> x of its vertical run in the collector strip
    for side, sgn in (("top", -1), ("bot", +1)):
        ly = lane_y[side]
        L = lanes[side]
        direct, viaed = groups[side]
        # B.Cu planarity: the direct (odd-row) traces must all be outside the via traces
        assert max(L.index(n_) for n_ in direct) < min(L.index(n_) for n_ in viaed), side
        # via traces: innermost turns first (no B.Cu crossings); down to its pad's y, via to F.Cu, under the
        # odd row to the between-row via, back to B.Cu, short stub to the pad. Pad order is free on F.Cu.
        vlist = list(reversed(viaed))
        for i, net in enumerate(vlist):
            n_ = PIN_MAP_INV[net]
            xc = xV0 + i * VP
            col_x_of[side][net] = xc
            px, py = pad_xy(n_)
            if JPR and net == "BIAS":
                # electrodes -> JP1 pad 2
                seg((x_tab_end, ly[net]), (xc, ly[net]), net); seg((xc, ly[net]), (xc, y_b), net)
                via((xc, y_b), net); seg((xc, y_b), (jp_pad["2"][0], y_b), net, "F.Cu")
                via((jp_pad["2"][0], y_b), net); seg((jp_pad["2"][0], y_b), jp_pad["2"], net)
                # R1 -> J1 pin 9 (RLDOUT): back over to this column, then the old path to pin 9
                r = "RLDOUT"
                seg(r_pad["1"], (r_pad["1"][0], y_r), r); via((r_pad["1"][0], y_r), r)
                seg((r_pad["1"][0], y_r), (xc, y_r), r, "F.Cu"); via((xc, y_r), r)
                seg((xc, y_r), (xc, py), r); via((xc, py), r)
                seg((xc, py), (mid_x(n_), py), r, "F.Cu"); via((mid_x(n_), py), r); seg((mid_x(n_), py), (px, py), r)
                # JP1 pad 3 -> R1 pad 2
                seg(jp_pad["3"], r_pad["2"], "DRL_R")
                # JP1 pad 1 -> J1 pin 4 (BIAS_PASSIVE): down, left to the riser, F.Cu down and under the odd row
                q = "BIAS_PASSIVE"; p4x, p4y = pad_xy(4)
                seg(jp_pad["1"], (jp_pad["1"][0], y_p), q); seg((jp_pad["1"][0], y_p), (x_pv, y_p), q); via((x_pv, y_p), q)
                seg((x_pv, y_p), (x_pv, p4y), q, "F.Cu"); seg((x_pv, p4y), (mid_x(4), p4y), q, "F.Cu")
                via((mid_x(4), p4y), q); seg((mid_x(4), p4y), (p4x, p4y), q)
                continue
            seg((x_tab_end, ly[net]), (xc, ly[net]), net); seg((xc, ly[net]), (xc, py), net)
            via((xc, py), net)
            seg((xc, py), (mid_x(n_), py), net, "F.Cu")
            via((mid_x(n_), py), net)
            seg((mid_x(n_), py), (px, py), net)
        # direct traces: innermost turns first and takes the pad nearest the J1 centre
        for i, net in enumerate(reversed(direct)):
            xc = xD0 + i * DP
            col_x_of[side][net] = xc
            px, py = pad_xy(PIN_MAP_INV[net])
            seg((x_tab_end, ly[net]), (xc, ly[net]), net); seg((xc, ly[net]), (xc, py), net); seg((xc, py), (px, py), net)
        col_pos.setdefault(side, [pos(PIN_MAP_INV[n_]) for n_ in vlist])
        ys = [pad_xy(PIN_MAP_INV[n_])[1] for n_ in reversed(direct)]
        assert all((b - a) * sgn > 0 for a, b in zip(ys, ys[1:])), (side, "direct order")

    # top and bottom via traces share columns: their vias must be >= 2 pad positions apart
    assert all(abs(a - b) >= 2 for a, b in zip(col_pos["top"], col_pos["bot"])), col_pos
    top_out = min(lane_y["top"].values()) - TW / 2 - EDGE
    bot_out = max(lane_y["bot"].values()) + TW / 2 + EDGE
    jp_bump = box(x_cols_end - 0.01, jy - 21.6, x_cols_end + 5.6, jy - 11.8) if JPR else None
    collector = unary_union(([jp_bump] if JPR else []) + [box(x_tab_end - 0.01, top_out, x_cols_end, bot_out),
                             box(x_cols_end - 0.01, jy - 5.6, x_end, jy + 5.6)])
    tab_polys, tab_pads, tab_texts, cut_lines, tab_stiff = [], [], [], [], []
    if p["TAB"]:
        pw, ph = p["TAB_PAD"]; PP = p["TAB_PAD_PITCH"]
        x_left_limit = xt9 - THW + p["TAB_GAP_MEANDER"]        # keep clear of the last meander
        for side, sgn in (("top", -1), ("bot", +1)):
            ly = lane_y[side]
            edge = top_out if side == "top" else bot_out
            y_in = max(ly.values()) if side == "top" else min(ly.values())    # innermost lane
            y_tap = y_in - sgn * 1.2                                           # below/above the lanes
            nets_sorted = sorted(col_x_of[side], key=lambda n_: col_x_of[side][n_])
            xs = [col_x_of[side][n_] for n_ in nets_sorted]
            n_pads = len(nets_sorted)
            width_pads = (n_pads - 1) * PP
            xc = max((xs[0] + xs[-1]) / 2, x_left_limit + pw / 2 + 0.6 + width_pads / 2)
            x_neck0, x_neck1 = xs[0] - 0.9, xs[-1] + 0.9
            y_neck_end = edge + sgn * p["TAB_NECK"]
            shift = max(abs(xc - width_pads / 2 - xs[0]), abs(xc + width_pads / 2 - xs[-1]))
            fan_h = max(6.0, shift * 0.75)
            y_fan_end = y_neck_end + sgn * fan_h
            y_pad = y_fan_end + sgn * (ph / 2 + 0.6)
            y_tab_end = y_pad + sgn * (ph / 2 + 0.8 + 6.5)
            x_tab0, x_tab1 = xc - width_pads / 2 - pw / 2 - 1.2, xc + width_pads / 2 + pw / 2 + 1.2
            neck = box(x_neck0, min(edge, y_neck_end) - 0.01, x_neck1, max(edge, y_neck_end) + 0.01)
            body = box(x_tab0, min(y_neck_end, y_tab_end), x_tab1, max(y_neck_end, y_tab_end))
            tab_polys += [neck, body]
            tab_stiff.append(box(x_tab0, min(y_pad - sgn * (ph / 2 + 0.6), y_tab_end), x_tab1, max(y_pad - sgn * (ph / 2 + 0.6), y_tab_end)))
            y_cut = edge + sgn * p["TAB_NECK"] / 2
            cut_lines.append([[x_neck0 + 0.25, y_cut], [x_neck1 - 0.25, y_cut]])
            tab_texts.append({"text": "CUT HERE", "x": round(x_neck1 + 1.0, 4), "y": round(y_neck_end + sgn * 1.4, 4),
                              "size": 1.0, "angle": 0, "just": "left"})
            for i, net in enumerate(nets_sorted):
                cx = xs[i]
                tx = xc - width_pads / 2 + i * PP
                via((cx, y_tap), net)
                seg((cx, y_tap), (cx, y_neck_end), net, "F.Cu")
                seg((cx, y_neck_end), (tx, y_fan_end), net, "F.Cu")
                seg((tx, y_fan_end), (tx, y_pad), net, "F.Cu")
                tab_pads.append({"x": round(tx, 4), "y": round(y_pad, 4), "net": net, "w": pw, "h": ph, "side": side})
                tab_texts.append({"text": net, "x": round(tx, 4), "y": round(y_pad + sgn * (ph / 2 + 0.6), 4), "size": 1.0, "angle": 90,
                                  "just": "left" if side == "top" else "right"})
        collector = unary_union([collector] + tab_polys)
    board = unary_union(list(islands.values()) + tabs + ribbons + [collector])
    board = board.buffer(0.2, join_style=1).buffer(-0.2, join_style=1).simplify(0.01, preserve_topology=True)

    hole_polys = [Point(h).buffer(p["HOLE_D"] / 2, quad_segs=16) for h in holes]
    stiff = unary_union(list(islands.values()) + tabs).intersection(board).buffer(-p["STIFF_INSET"], join_style=2)
    stiff = stiff.difference(unary_union(hole_polys).buffer(0.2, quad_segs=16))
    if tab_stiff:
        stiff = unary_union([stiff] + [t.buffer(-p["STIFF_INSET"], join_style=2) for t in tab_stiff])
    stiff_front = box(xV0 - 0.5, jy - 5.6, x_end, jy + 5.6).intersection(board).buffer(-p["STIFF_INSET"], join_style=2)
    parts = []
    if JPR:
        # front stiffener behind the jumper bump too (parts on the back need a firm backing)
        sfb = box(x_cols_end - 0.3, jy - 21.6, x_cols_end + 5.6, jy - 11.8).intersection(board).buffer(-p["STIFF_INSET"], join_style=2)
        stiff_front = unary_union([stiff_front, sfb])
        parts = [{"ref": "JP1", "x": rnd(jp_pad["2"])[0], "y": rnd(jp_pad["2"])[1], "side": "back",
                  "footprint": "Jumper:SolderJumper-3_P1.3mm_Open_Pad1.0x1.5mm",
                  "pads": {k: list(rnd(v)) for k, v in jp_pad.items()}, "pad_size": [1.0, 1.5],
                  "pad_nets": {"1": "BIAS_PASSIVE", "2": "BIAS", "3": "DRL_R"}},
                 {"ref": "R1", "x": rnd(((r_pad["1"][0] + r_pad["2"][0]) / 2, 0))[0], "y": round((r_pad["1"][1] + r_pad["2"][1]) / 2, 4),
                  "side": "back", "footprint": "Resistor_SMD:R_0603_1608Metric_Pad0.98x0.95mm_HandSolder",
                  "pads": {k: list(rnd(v)) for k, v in r_pad.items()}, "pad_size": [0.95, 0.975],
                  "pad_nets": {"1": "RLDOUT", "2": "DRL_R"}}]

    for k in range(1, N + 1):
        for r in range(4):
            q = E(k, r)
            fps.append({"ref": "E%d" % (4 * (k - 1) + r + 1), "x": round(q[0], 4), "y": round(q[1], 4), "rot": 0 if r < 2 else 180})
    fps.append({"ref": "J1", "x": round(jx, 4), "y": round(jy, 4), "rot": 0})
    j1_pads = {str(n): list(rnd(pad_xy(n))) for n in range(1, 43)}
    return dict(board=board, stiff=stiff, stiff_front=stiff_front, fps=fps, tracks=tracks, holes=holes, vias=vias,
                tab_pads=tab_pads, tab_texts=tab_texts, cut_lines=cut_lines, parts=parts,
                j1_pads=j1_pads, jx=jx, jy=jy, E=E, ribbons=ribbons)


PIN_MAP_INV = {v: k for k, v in PIN_MAP.items()}


def main():
    here = os.path.dirname(os.path.abspath(__file__))
    out = os.path.join(here, P["OUT_DIR"]); os.makedirs(out, exist_ok=True)
    b = build()
    board, stiff = b["board"], b["stiff"]
    ok = board.is_valid and board.geom_type == "Polygon"
    print("geometry check:", "OK" if ok else "PROBLEM", "| tracks:", len(b["tracks"]), "| vias:", len(b["vias"]))
    sg = [stiff] if stiff.geom_type == "Polygon" else list(stiff.geoms)
    sf = b["stiff_front"]
    pm = dict(PIN_MAP)
    if P["BIAS_JUMPER"]:
        pm[9] = "RLDOUT"; pm[4] = "BIAS_PASSIVE"
    pin_table = sorted(pm.items())
    data = {"params": {k: v for k, v in P.items()},
            "info": {"width": round(board.bounds[2] - board.bounds[0], 2), "height": round(board.bounds[3] - board.bounds[1], 2)},
            "outline_rings": rings(board),
            "holes": [{"x": round(h[0], 4), "y": round(h[1], 4), "d": P["HOLE_D"]} for h in b["holes"]],
            "stiffener_polys": [[rnd(q) for q in g.exterior.coords] for g in sg],
            "stiffener_hole_rings": [[rnd(q) for q in h.coords] for g in sg for h in g.interiors],
            "stiffener_front_polys": [[rnd(q) for q in gg.exterior.coords] for gg in (sf.geoms if hasattr(sf, "geoms") else [sf])],
            "footprints": b["fps"], "tracks": b["tracks"], "vias": b["vias"], "fold_lines": [],
            "via_drill": P["VIA_DRILL"], "via_pad": P["VIA_PAD"], "track_width": P["TRACE_W"], "track_layer": "B.Cu",
            "pin_table": [[n, net] for n, net in pin_table],
            "columns": P["COLUMNS"], "rows": 4, "special_rows": 4, "split_special": False,
            "j1_pins": 42, "j1_pads": b["j1_pads"],
            "tab_pads": b["tab_pads"], "tab_texts": b["tab_texts"], "cut_lines": b["cut_lines"], "parts": b["parts"]}
    json.dump(data, open(os.path.join(out, "geometry.json"), "w"))
    with open(os.path.join(out, "J1_pin_table.csv"), "w", newline="") as f:
        w = csv.writer(f); w.writerow(["pin", "net", "ExG_J24_signal"])
        for n, net in pin_table:
            w.writerow([n, net, EXG[n]])
    with open(os.path.join(out, "bipolar_pairs.csv"), "w", newline="") as f:
        w = csv.writer(f); w.writerow(["channel", "P_net", "N_net", "P_pin", "N_pin", "island", "rings"])
        rows = []
        for n, net in PIN_MAP.items():
            if n == 9:
                continue
            sig = EXG[n]
            if sig.endswith("P"):
                npin = n - 2
                rows.append((sig[:-1].replace("_IN", ""), net, PIN_MAP[npin], n, npin))
        for ch, pn, nn, pp, np_ in sorted(rows):
            e = int(pn[1:]); isl = (e - 1) // 4 + 1; isl += isl >= 5
            w.writerow([ch, pn, nn, pp, np_, isl, "1+2" if (e - 1) % 4 == 0 else "3+4"])
    try:
        import ezdxf
        for name, rs in (("outline.dxf", data["outline_rings"]), ("stiffener.dxf", data["stiffener_polys"])):
            doc = ezdxf.new(units=4); msp = doc.modelspace()
            for ring in rs:
                msp.add_lwpolyline([(x, -y) for x, y in ring], close=True)
            doc.saveas(os.path.join(out, name))
    except ImportError:
        pass
    import matplotlib; matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.patches import Polygon as MP, Circle, Rectangle
    fig, ax = plt.subplots(figsize=(14, 8), dpi=160)
    ax.add_patch(MP(list(board.exterior.coords), fc="#E8B04A", ec="#8A5A1A", lw=0.3))
    for h in board.interiors:
        ax.add_patch(MP(list(h.coords), fc="white", ec="#8A5A1A", lw=0.3))
    for gg in sg:
        ax.add_patch(MP(list(gg.exterior.coords), fc="#8A5A1A", alpha=0.25, ec="#3A2408", lw=0.3, ls="--"))
    for gg in (sf.geoms if hasattr(sf, "geoms") else [sf]):
        ax.add_patch(MP(list(gg.exterior.coords), fc="none", ec="#1F5FA8", lw=0.5, ls=":"))
    for t in b["tracks"]:
        pts = [t["start"]] + ([t["mid"]] if "mid" in t else []) + [t["end"]]
        ax.plot([q[0] for q in pts], [q[1] for q in pts], color="#1F5FA8" if t["layer"] == "F.Cu" else "#6E3A08", lw=0.15)
    for v in b["vias"]:
        ax.add_patch(Circle((v["x"], v["y"]), P["VIA_PAD"] / 2, fc="#888", ec="none"))
    for f in b["fps"]:
        if f["ref"].startswith("E"):
            ax.add_patch(Circle((f["x"], f["y"]), 5.0, fc="#F2C66D", ec="#5A3A10", lw=0.4))
    for h in data["holes"]:
        ax.add_patch(Circle((h["x"], h["y"]), h["d"] / 2, fc="white", ec="#8A5A1A", lw=0.3))
    for prt in b["parts"]:
        for k, (x, y) in prt["pads"].items():
            w, h = prt["pad_size"] if prt["ref"] == "JP1" else (0.95, 0.975)
            ax.add_patch(Rectangle((x - w / 2, y - h / 2), w, h, fc="#2E7D32", ec="none"))
    for tp in b["tab_pads"]:
        ax.add_patch(Rectangle((tp["x"] - tp["w"] / 2, tp["y"] - tp["h"] / 2), tp["w"], tp["h"], fc="#C9A227", ec="#5A3A10", lw=0.3))
        ax.text(tp["x"], tp["y"] + (2.2 if tp["side"] == "bot" else -2.2), tp["net"], fontsize=3, ha="center", va="center", rotation=90)
    for (a, c) in b["cut_lines"]:
        ax.plot([a[0], c[0]], [a[1], c[1]], color="#B00020", lw=0.6, ls="--")
    for n, (x, y) in b["j1_pads"].items():
        ax.add_patch(Rectangle((x - 0.203, y - 0.089), 0.406, 0.178, fc="#C0392B" if n == "1" else "#555"))
    ax.set_aspect("equal"); ax.invert_yaxis(); ax.autoscale_view(); ax.axis("off")
    ax.set_title("36-electrode vertical-island flex (compact): %.1f x %.1f mm" % (data["info"]["width"], data["info"]["height"]), fontsize=9)
    fig.savefig(os.path.join(out, "preview.png"), bbox_inches="tight")
    print(json.dumps(data["info"]))


if __name__ == "__main__":
    main()
