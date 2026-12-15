"""
gen_compact.py - compact 56-electrode chevron flex: rows 8 mm apart, all bridges above and
below the electrodes, every trace flowing to the right end, max band length 230 mm.

    python gen_compact.py        -> out_compact/geometry.json (+ outline.dxf, stiffener.dxf, preview.png)

Load with apply_in_kicad.py:  GEOM = r".../out_compact/geometry.json"

Layout
  * 14 chevron islands, 4 electrodes each (rows 1 and 3 shifted half a pitch), stiffened
  * a stiffened tab above row 1 and below row 4 of every island
  * between neighbouring tabs, two hairpin loops on each side:
        top:    inner loop = row-1 channels, outer loop = row-2 channels
        bottom: inner loop = row-4 channels, outer loop = row-3 channels
    the loop after island k carries that row's channels of islands 1..k (max 13 traces)
  * row-2 / row-3 traces hop over the inner bundle on F.Cu with two vias, on the tab
  * island 14 merges into a stiffened collector at the right end; the tail hangs below it
"""
import json, math, os
from shapely.geometry import LineString, Point, box
from shapely.ops import unary_union
from gen_chevron import hairpin, offset_pieces, sample, to_global, rnd, rings

P = dict(
    N_COLS=14, N_ROWS=5, PITCH=15.0, ROW_PITCH=8.0,
    ISLAND_R=5.0,                 # island reaches 5 mm from the electrode centre line
    TAB_HW=2.25,
    TRACE_W=0.1, TRACE_PITCH=0.2, EDGE=0.32,
    LOOP_r=2.0, LEAD=0.3, LOOP_H=3.0,   # hairpin foot radius, leg length
    SLOT=0.6,                     # gap between the inner loops and the outer bundle
    HOP_DX=0.8,                   # hop column offset from the tab centre
    VIA_DRILL=0.3, VIA_PAD=0.55, VIA_OFF=4.4,
    FOLD_L=6.0,                   # unstiffened fold strip between island and loops (0 = flat board, tail below)
    FOLD_GAP=6.0,                 # stiff sewing pad between the island edge and the fold strip
    SEW_HW=4.5,                   # half-width of the sewing pad: 9 mm wide (tab is 4.5 mm)
    SEW_HOLE_D=1.2, SEW_HOLE_DX=3.0,    # one sewing hole each side of the traces
    MAX_LEN=230.0, TAIL_W=58.0, TAIL_L=25.0,
    STIFF_END_BLOCK=False,     # True = old solid stiffened end slab
    POST_BUILD=None,           # optional hook(p, board, stiff, fps, tracks, vias, info) -> stiff
    STAGGER=None,              # x offset of rows 1/3/5 vs rows 2/4 (None = half the pitch)
    LOOPS_PER_GAP=1,           # hairpin arches in series between neighbouring tabs (more = more stretch, lower loops)
    LEAD_OUT=1.0,              # straight leads between the fold strip and the loop zone (keeps folded loops off the sewing holes)
    OUT_DIR=None,
    FLAT=False,                # True: nothing folds; serpentines start right at the stiff sewing latches
    STIFF_MODE="island",       # "island" = whole island stiff; "discs" = one disc behind each electrode
    STIFF_DISC_D=11.0,         # disc diameter in "discs" mode
    RIBBON_FULL=False,
    LATCH_LOOPS=False,         # True: one serpentine per gap and side, straight from latch to latch (needs FLAT)
    LATCH_H=6.5, LATCH_LANE0=0.5, LATCH_HOLE_D=5.2,   # latch height, first lane, hole row (from the island edge)
    LATCH_LOOP_r=2.8, LATCH_LOOP_H=5.0,
    J1_MODEL=None,             # e.g. "molex_505066_42": route to PIN_MAP with a two-layer crossbar
    PIN_MAP=None, NET_NAMES=None,   # name -> J1 pin; generator position (1..) -> name
    XBAR_PITCH=1.0, XBAR_COL=0.5,
    BIAS_JUMPER=None,          # {"passive_pin": 4, "drl_pin": 9}: BIAS electrodes -> JP1 (bridged 1-2) -> passive pin, or 2-3 -> R1 -> DRL pin
    PASSIVE_NET="BIAS_PASSIVE", DRL_NET="RLDOUT",
    TEST_PADS=None,            # {"d": 1.6, "step": 1.6, "gap": 3.0}: break-off test field beyond the connector         # True: every loop ribbon as wide as the fullest one (bare polyimide around the traces)              # output folder (None = out_compact / out_compact<rows>)
    # column order (same as apply_in_kicad.py): "E" = N_ROWS signal electrodes, else the net of the whole column
    COLUMNS=["E", "E", "E", "REF", "E", "E", "E", "E", "E", "E", "BIAS", "E", "E", "E"],
    # REF / BIAS columns: rows 1-4 are REF / BIAS, row 5 is a signal electrode (E61 in column 4, E62 in column 11)
    SPECIAL_ROWS=4,
    # True: every REF / BIAS electrode gets its own trace (REF1-REF4, BIAS1-BIAS4); the AFE side decides
    # whether to short them. False: each column is shorted on the flex into one REF / one BIAS net.
    SPLIT_SPECIAL=True,
    # J1 = Connector_PinHeader_1.27mm:PinHeader_2x40_P1.27mm_Vertical_SMD, mounted on the BACK
    # 62 signals + REF1-4 + BIAS1-4 = 70 nets, + 9 GND + SHIELD = 80 pins
    J1_PINS=80, J1_PITCH=1.27, J1_COL_DX=1.95, J1_PAD=(2.4, 0.74),
    J1_FIXED={8: "GND", 16: "GND", 24: "GND", 32: "GND", 40: "GND", 48: "GND", 56: "GND", 64: "GND", 72: "GND", 80: "SHIELD"},
    JOG=0.25,                     # spacing between jog columns in the end block
    ORIGIN=(40.0, 60.0), ARC_STEP=2.0, STIFF_INSET=0.3,
)
def ch(n): return f"CH{n:02d}"


def shift_piece(q, dx):
    """move a local hairpin piece dx along the loop direction"""
    if q[0] == "L":
        return ("L", (q[1][0] + dx, q[1][1]), (q[2][0] + dx, q[2][1]))
    _, c, r, a0, a1 = q
    return ("A", (c[0] + dx, c[1]), r, a0, a1)


def side_rows(n_rows):
    """rows routed out the top / bottom, inner (= tab row) first: 4 rows -> [0,1],[3,2]; 5 -> [0,1],[4,3,2]"""
    top = [0, 1]
    bot = list(range(n_rows - 1, 1, -1))
    return top, bot

def label_of(pos, columns, rows=None, special_rows=None, split=None):
    """generator position (1..N_COLS*N_ROWS, column-major) -> schematic net label.
    Signal columns: E1-E5, E6-E10 ... top row first. REF/BIAS columns: their first `special_rows` rows
    carry REF/BIAS; any rows below that are extra signals numbered after all others (5 rows: E61, E62)."""
    rows = rows or P["N_ROWS"]
    special_rows = P["SPECIAL_ROWS"] if special_rows is None else special_rows
    split = P.get("SPLIT_SPECIAL", False) if split is None else split
    col, row = (pos - 1) // rows, (pos - 1) % rows
    if columns[col] != "E":
        if row < special_rows:
            return columns[col] + (str(row + 1) if split else "")
        n_sig = sum(1 for c in columns if c == "E") * rows
        i = sum(1 for c in columns[:col] if c != "E")
        return "E%d" % (n_sig + i * (rows - special_rows) + (row - special_rows) + 1)
    sig_col = sum(1 for c in columns[:col] if c == "E")
    return "E%d" % (sig_col * rows + row + 1)

def staircase(items, x0, jog, seg):
    """items: list of (net, y_from, y_to) in top-to-bottom order, monotone. Draws horizontal ->
    vertical jog -> horizontal without crossings. Returns the x where every trace is at y_to."""
    down = [i for i, it in enumerate(items) if it[2] > it[1] + 1e-9]
    up = [i for i, it in enumerate(items) if it[2] < it[1] - 1e-9]
    xs = {}
    for rank, i in enumerate(down):            # lower traces jog first
        xs[i] = x0 + (len(down) - 1 - rank) * jog
    for rank, i in enumerate(up):              # upper traces jog first
        xs[i] = x0 + rank * jog
    x_end = x0 + max(len(down), len(up), 1) * jog
    for i, (net, ya, yb) in enumerate(items):
        if i in xs:
            seg((x0, ya), (xs[i], ya), net); seg((xs[i], ya), (xs[i], yb), net); seg((xs[i], yb), (x_end, yb), net)
        else:
            seg((x0, ya), (x_end, ya), net)
    return x_end

def route_end_block(p, stubs, x_tab_top, x_tab_bot, y_row1, y_row4, y_mid, x_max, seg, vias):
    """y_row1 / y_row4: centre of the top-most / bottom-most electrode row of the last island"""
    TP, JOG = p["TRACE_PITCH"], p["JOG"]
    # --- top set: sorted top-to-bottom; turns down, lowest trace turns first (left-most column)
    top = sorted([s for s in stubs if s[0] == "top"], key=lambda s: s[1][1])
    bot = sorted([s for s in stubs if s[0] == "bot"], key=lambda s: -s[1][1])     # bottom-most first
    nT, nB = len(top), len(bot)
    xT0 = x_tab_top + p["TAB_HW"] + 2.3          # first column right of the top stubs (and the sewing holes)
    xB0 = max(x_tab_top + 1.5,                   # bottom columns stay right of the row-3 via
              x_tab_bot + p["TAB_HW"] + 0.5)     # ... and right of the bottom stubs (5 rows: tab row is shifted)
    yT0 = y_row1 + 2.0                           # top band, just under row 1
    yB0 = y_row4 - 2.0                           # bottom band, just above row 4
    x_band_end = max(xT0 + nT * TP, xB0 + nB * TP) + 0.5
    band = []                                    # (net, y) top to bottom after the turns
    for i, (_, (sx, sy), net) in enumerate(top):
        xc = xT0 + (nT - 1 - i) * TP
        yt = yT0 + i * TP
        seg((sx, sy), (xc, sy), net); seg((xc, sy), (xc, yt), net); seg((xc, yt), (x_band_end, yt), net)
        band.append((net, yt))
    bot_band = []
    for i, (_, (sx, sy), net) in enumerate(bot):
        xc = xB0 + (nB - 1 - i) * TP
        yt = yB0 - i * TP
        seg((sx, sy), (xc, sy), net); seg((xc, sy), (xc, yt), net); seg((xc, yt), (x_band_end, yt), net)
        bot_band.append((net, yt))
    band += list(reversed(bot_band))
    # --- J1 approach lines: pin p sits at y_app(p); far-column pins come in between near pads
    P_, half = p["J1_PITCH"] / 2, p["J1_PINS"] / 2
    y_pair0 = y_mid - (half - 1) * p["J1_PITCH"] / 2
    y_app = lambda pin: y_pair0 - P_ + (pin - 1) * P_
    # --- stage 1: spread the 56 traces onto the 56 approach lines, in order
    x1 = staircase([(net, y, y_app(i + 1)) for i, (net, y) in enumerate(band)], x_band_end, JOG, seg)
    slots = [(net, y_app(i + 1)) for i, (net, _) in enumerate(band)]
    # --- REF / BIAS bus on F.Cu: keep the top-most trace of each, end the others on a via
    labels = {net: label_of(int(net[2:]), p["COLUMNS"], p["N_ROWS"], p["SPECIAL_ROWS"], p["SPLIT_SPECIAL"]) for net, _ in slots}
    x_bus = x1 + 0.8
    keep, bus_x = [], {}
    for name in ("REF", "BIAS"):
        mem = [(net, y) for net, y in slots if labels[net] == name]
        if len(mem) > 1:
            for net, y in mem:
                seg((x1, y), (x_bus, y), net)
                vias.append({"x": round(x_bus, 4), "y": round(y, 4), "net": net})
            for (n_a, ya), (n_b, yb) in zip(mem[:-1], mem[1:]):
                seg((x_bus, ya), (x_bus, yb), n_a, "F.Cu")
            keep.append(mem[0][0])
            bus_x[name] = x_bus
            x_bus += 1.0
    dup = {net for net, _ in slots if labels[net] in ("REF", "BIAS") and net not in keep}
    x2 = x_bus + 0.2
    for net, y in slots:
        if net not in dup and labels[net] not in ("REF", "BIAS"):
            seg((x1, y), (x2, y), net)
        elif net in keep:
            seg((bus_x[labels[net]], y), (x2, y), net)
    # --- stage 2: move the remaining traces onto their final pins (skipping GND / SHIELD)
    remain = [(net, y) for net, y in slots if net not in dup]
    free_pins = [q for q in range(1, p["J1_PINS"] + 1) if q not in p["J1_FIXED"]]
    assert len(free_pins) == len(remain), (len(free_pins), len(remain))
    x3 = staircase([(net, y, y_app(pin)) for (net, y), pin in zip(remain, free_pins)], x2, JOG, seg)
    # --- final approach to the pads (J1 on the back: pin 1 = far column, top)
    pw = p["J1_PAD"][0]
    jx = x3 + 0.6 + pw / 2 + p["J1_COL_DX"]         # J1 centre
    x_near, x_far = jx - p["J1_COL_DX"], jx + p["J1_COL_DX"]
    table = []
    for (net, _), pin in zip(remain, free_pins):
        ya = y_app(pin)
        pair_y = y_pair0 + ((pin - 1) // 2) * p["J1_PITCH"]
        if pin % 2 == 0:                            # near column: straight in
            seg((x3, ya), (x_near, ya), net)
        else:                                        # far column: between near pads, jog in the gap
            seg((x3, ya), (jx, ya), net); seg((jx, ya), (jx, pair_y), net); seg((jx, pair_y), (x_far, pair_y), net)
        table.append((pin, labels[net]))
    for q, name in p["J1_FIXED"].items():
        table.append((q, name))
    table.sort()
    return jx, table, y_mid

# ------------------------------------------------------------------ fixed pin map: two-layer crossbar
# J1 footprint pads (footprint coordinates, front side) for J1_MODEL = "molex_505066_42"
def j1_model_pads(model):
    if model == "molex_505066_42":     # SlimStack 0.35 mm, odd pins one row, even pins the other
        return {q: (-3.5 + ((q - 1) // 2) * 0.35, -0.9754 if q % 2 else 0.9246) for q in range(1, 43)}, (0.1778, 0.4064), 5.2
    raise ValueError(model)


def route_end_block_xbar(p, stubs, x_tab_top, x_tab_bot, y_row1, y_row4, y_mid, x_max, seg, vias):
    """Like route_end_block, but every net goes to the pin given in p["PIN_MAP"] (name -> pin):
    the band is spread onto source lines (1 mm pitch, B.Cu), each net gets one column where it drops
    through a via to an F.Cu vertical and comes back on a target line (half a pitch off the source lines),
    then the target lines fan in onto the pads: odd row from above, even row from below.
    Nets with the same name (BIAS) share one column, so they are joined there."""
    TP, JOG = p["TRACE_PITCH"], p["JOG"]
    names = p["NET_NAMES"]
    name = lambda net: names[int(net[2:])]
    # --- same turns as route_end_block: top set down, bottom set up, into one band
    top = sorted([s for s in stubs if s[0] == "top"], key=lambda s: s[1][1])
    bot = sorted([s for s in stubs if s[0] == "bot"], key=lambda s: -s[1][1])
    nT, nB = len(top), len(bot)
    xT0 = x_tab_top + p["TAB_HW"] + 2.3
    xB0 = max(x_tab_top + 1.5, x_tab_bot + p["TAB_HW"] + 0.5)
    yT0, yB0 = y_row1 + 2.0, y_row4 - 2.0
    x_band_end = max(xT0 + nT * TP, xB0 + nB * TP) + 0.5
    band, bot_band = [], []
    for i, (_, (sx, sy), net) in enumerate(top):
        xc = xT0 + (nT - 1 - i) * TP; yt = yT0 + i * TP
        seg((sx, sy), (xc, sy), net); seg((xc, sy), (xc, yt), net); seg((xc, yt), (x_band_end, yt), net)
        band.append((net, yt))
    for i, (_, (sx, sy), net) in enumerate(bot):
        xc = xB0 + (nB - 1 - i) * TP; yt = yB0 - i * TP
        seg((sx, sy), (xc, sy), net); seg((xc, sy), (xc, yt), net); seg((xc, yt), (x_band_end, yt), net)
        bot_band.append((net, yt))
    band += list(reversed(bot_band))
    # --- source lines, 1 mm apart, same order
    LP = p["XBAR_PITCH"]
    n = len(band)
    yS0 = y_mid - (n - 1) / 2 * LP
    src = [(net, yS0 + i * LP) for i, (net, _) in enumerate(band)]
    x1 = staircase([(net, y, ys) for (net, y), (_, ys) in zip(band, src)], x_band_end, JOG, seg)
    # --- targets
    pmap = p["PIN_MAP"]
    tnames = sorted({name(net) for net, _ in src}, key=lambda nm: pmap[nm])
    missing = [nm for nm in tnames if nm not in pmap]
    assert not missing, "no pin for " + str(missing)
    fpads, (pw, ph), half_len = j1_model_pads(p["J1_MODEL"])
    CW = p["XBAR_COL"]
    x_c0 = x1 + 0.8
    x_cols = {nm: x_c0 + i * CW for i, nm in enumerate(tnames)}
    jx = x_c0 + (len(tnames) - 1) * CW + 1.2 + half_len       # connector centre
    JP = bool(p.get("BIAS_JUMPER")) and "BIAS" in tnames
    TPAD = bool(p.get("TEST_PADS"))
    x_jp = jx + half_len + 3.0                                  # jumper centre (right of the connector)
    branch = {}
    jy = y_mid
    # J1 on the back: the footprint is mirrored left-right
    pad_xy = {q: (jx - fx, jy + fy) for q, (fx, fy) in fpads.items()}
    grid = lambda y: yS0 + LP / 2 + math.floor((y - yS0 - LP / 2) / LP) * LP   # half-grid slot at or below y
    odd = sorted([nm for nm in tnames if pmap[nm] % 2], key=lambda nm: pad_xy[pmap[nm]][0])
    even = sorted([nm for nm in tnames if not pmap[nm] % 2], key=lambda nm: pad_xy[pmap[nm]][0])
    y_odd_pad = min(y for q, (x, y) in pad_xy.items() if q % 2)
    y_even_pad = max(y for q, (x, y) in pad_xy.items() if not q % 2)
    t0_odd = grid(y_odd_pad - ph / 2 - 0.6)
    t0_even = grid(y_even_pad + ph / 2 + 0.6) + LP
    tgt = {}
    for k, nm in enumerate(odd):
        tgt[nm] = t0_odd - k * LP
    for k, nm in enumerate(even):
        tgt[nm] = t0_even + k * LP
    # --- crossbar
    for nm in tnames:
        xc = x_cols[nm]
        ylist = [y_ for net, y_ in src if name(net) == nm]
        nets = [net for net, y_ in src if name(net) == nm]
        yt = tgt[nm]
        if len(ylist) == 1 and abs(ylist[0] - yt) <= LP / 2 + 1e-6:
            # source and target are neighbours: no line in between, so a short jog on B.Cu does it (no vias)
            seg((x1, ylist[0]), (xc, ylist[0]), nets[0]); seg((xc, ylist[0]), (xc, yt), nets[0])
        else:
            for net, y_ in zip(nets, ylist):
                seg((x1, y_), (xc, y_), net)
                vias.append({"x": round(xc, 4), "y": round(y_, 4), "net": net})
            stops = sorted(set(ylist + [yt]))
            for ya_, yb_ in zip(stops[:-1], stops[1:]):          # F.Cu riser, split at every via
                seg((xc, ya_), (xc, yb_), nets[0], "F.Cu")
            vias.append({"x": round(xc, 4), "y": round(yt, 4), "net": nets[0]})
        q = pmap[nm]
        px, py = pad_xy[q]
        if JP and nm == "BIAS":
            # BIAS is the outermost odd line: it runs on past the connector to the jumper's middle pad,
            # with a test-branch via just after the connector
            xv = jx + half_len + 0.8
            seg((xc, yt), (xv, yt), nets[0]); seg((xv, yt), (x_jp, yt), nets[0]); seg((x_jp, yt), (x_jp, jy), nets[0])
            branch[nm] = (xv, yt, nets[0])
        elif TPAD:
            xv = px - 0.15                       # test-branch via on the target line, just before the turn
            seg((xc, yt), (xv, yt), nets[0]); seg((xv, yt), (px, yt), nets[0]); seg((px, yt), (px, py), nets[0])
            branch[nm] = (xv, yt, nets[0])
        else:
            seg((xc, yt), (px, yt), nets[0]); seg((px, yt), (px, py), nets[0])
    table = [(q, next((nm for nm in tnames if pmap[nm] == q), "NC")) for q in sorted(fpads)]
    extra = {}
    if JP:
        # jumper JP1 (3 pads, bridged 1-2) and R1 (330 kOhm), both on the back next to J1
        jp = p["BIAS_JUMPER"]
        gridS = lambda y: yS0 + round((y - yS0) / LP) * LP      # on the source grid = between target lines
        p_pas, p_drl = jp["passive_pin"], jp["drl_pin"]
        (xp_p, yp_p), (xp_d, yp_d) = pad_xy[p_pas], pad_xy[p_drl]
        # mirrored footprint: pad 1 lands right of pad 2, pad 3 left
        jp_pads = {"1": (x_jp + 1.3, jy), "2": (x_jp, jy), "3": (x_jp - 1.3, jy)}
        xr, yr = x_jp - 1.3, jy - 4.0 if yp_d < jy else jy + 4.0
        sgn_d = -1 if yp_d < jy else 1
        r_pads = {"1": (xr, yr + sgn_d * 0.9125), "2": (xr, yr - sgn_d * 0.9125)}   # pad 1 -> DRL pin, pad 2 -> jumper
        y_d = gridS(jy + sgn_d * 6.0)
        y_p = gridS(jy - sgn_d * 6.0)
        # jumper pad 3 -> R1 -> DRL pin
        seg(jp_pads["3"], r_pads["2"], "DRL_R")
        seg(r_pads["1"], (xr, y_d), p["DRL_NET"]); seg((xr, y_d), (xp_d, y_d), p["DRL_NET"]); seg((xp_d, y_d), (xp_d, yp_d), p["DRL_NET"])
        # jumper pad 1 -> passive bias pin (other side of the connector if it is in the other row)
        seg(jp_pads["1"], (jp_pads["1"][0], y_p), p["PASSIVE_NET"]); seg((jp_pads["1"][0], y_p), (xp_p, y_p), p["PASSIVE_NET"])
        seg((xp_p, y_p), (xp_p, yp_p), p["PASSIVE_NET"])
        table = [(q, p["PASSIVE_NET"] if q == p_pas else p["DRL_NET"] if q == p_drl else lab) for q, lab in table]
        extra["parts"] = [{"ref": "JP1", "x": round(x_jp, 4), "y": round(jy, 4), "rot": 0, "side": "back",
                           "pads": {k: [round(a, 4), round(b, 4)] for k, (a, b) in jp_pads.items()},
                           "pad_nets": {"1": p["PASSIVE_NET"], "2": "BIAS", "3": "DRL_R"}, "pad_size": [1.0, 1.5]},
                          {"ref": "R1", "x": round(xr, 4), "y": round(yr, 4), "rot": 90, "side": "back",
                           "pads": {k: [round(a, 4), round(b, 4)] for k, (a, b) in r_pads.items()},
                           "pad_nets": {"1": p["DRL_NET"], "2": "DRL_R"}, "pad_size": [0.95, 0.975]}]
        x_end = x_jp + 1.3 + 0.5
    else:
        x_end = jx + half_len
    if TPAD:
        # break-off test field: every branch runs on F.Cu (free on this side) past the break line to a 1.6 mm pad
        tp = p["TEST_PADS"]
        x_break = x_end + tp["gap"]
        xf0 = x_break + tp["gap"]
        pads_out = []
        for grp in (odd, even):
            for k, nm in enumerate(grp):
                xv, yv, net = branch[nm]
                xe = xf0 + k * tp["step"]
                vias.append({"x": round(xv, 4), "y": round(yv, 4), "net": net})
                seg((xv, yv), (xe, yv), net, "F.Cu")
                pads_out.append({"x": round(xe, 4), "y": round(yv, 4), "d": tp["d"], "net": net, "name": nm})
        x_field_end = xf0 + (max(len(odd), len(even)) - 1) * tp["step"] + tp["d"] / 2 + 1.0
        extra.update(test_pads=pads_out, x_break=x_break, x_field_end=x_field_end)
        x_end = x_field_end
    extra["x_end"] = x_end
    return jx, table, jy, {str(q): [round(x, 4), round(y, 4)] for q, (x, y) in pad_xy.items()}, half_len, extra


def build(p=P):
    ox, oy = p["ORIGIN"]
    Pt, DY, N, R = p["PITCH"], p["ROW_PITCH"], p["N_COLS"], p["N_ROWS"]
    TOP_ROWS, BOT_ROWS = side_rows(R)
    nch = lambda k, r: ch(R * (k - 1) + r + 1)
    TP, EDGE, TW = p["TRACE_PITCH"], p["EDGE"], p["TRACE_W"]
    IR, THW = p["ISLAND_R"], p["TAB_HW"]
    Wr = lambda n: (n - 1) * TP + TW + 2 * EDGE
    g = Pt - 2 * THW
    NL = p["LOOPS_PER_GAP"]
    R_ = (g / NL - 2 * p["LEAD"] - 2 * p["LOOP_r"]) / 2
    assert R_ > 0.8, "loops too tight: fewer LOOPS_PER_GAP or a larger PITCH"
    SG = Pt / 2 if p["STAGGER"] is None else p["STAGGER"]
    rise = p["LOOP_r"] + p["LOOP_H"] + R_                     # centreline rise of a loop
    band_in = EDGE + TW / 2 + (N - 1) * TP + TW / 2 + EDGE    # inner bundle depth
    FL = 0.0 if p.get("FLAT") else p["FOLD_L"]
    LAT = bool(FL) or bool(p.get("FLAT"))      # sewing latches + end block routed to J1
    FG = p["FOLD_GAP"] if LAT else 0.0
    PRE = FG + FL + (p["LEAD_OUT"] if FL else 0.0)             # distance from island edge to where the loop zone starts
    step = band_in / 2 + rise + Wr(N) / 2 + p["SLOT"] + band_in / 2 + 0.6     # one loop level further out
    zone = PRE + 1.0 + (len(TOP_ROWS) - 1) * step + band_in + rise + Wr(N) / 2 + 0.4

    x0 = ox + IR
    y0 = oy + zone + 2                                        # row-1 centre
    def E(k, r):
        return (x0 + (k - 1) * Pt + (SG if r % 2 == 0 else 0), y0 + r * DY)
    islands = {k: LineString([E(k, r) for r in range(R)]).buffer(IR, cap_style=1, join_style=2, mitre_limit=1.6)
               for k in range(1, N + 1)}
    x_max = islands[1].bounds[0] + p["MAX_LEN"]          # band length measured from the first island's tip
    tracks, vias, ribbons, tabs, fps = [], [], [], [], []
    sew_pads, sew_holes = [], []
    stubs = []

    def seg(a, b, net, layer="B.Cu"):
        if math.hypot(a[0] - b[0], a[1] - b[1]) > 1e-6:
            tracks.append({"type": "line", "start": rnd(a), "end": rnd(b), "net": net, "layer": layer})
    def add_pieces(gp, net):
        for q in gp:
            if q[0] == "GL":
                tracks.append({"type": "line", "start": rnd(q[1]), "end": rnd(q[2]), "net": net, "layer": "B.Cu"})
            else:
                tracks.append({"type": "arc", "start": rnd(q[1]), "mid": rnd(q[2]), "end": rnd(q[3]), "net": net, "layer": "B.Cu"})


    info_latch = None
    if p.get("LATCH_LOOPS"):
        # ---- one serpentine per gap and side, straight from latch to latch (version 2) ----
        assert all(len(r_) == 2 for r_ in (TOP_ROWS, BOT_ROWS)), "latch loops: 4 rows (2 per side)"
        LW, LH = 2 * p["SEW_HW"], p["LATCH_H"]
        nl = 2 * N                                            # lanes per side
        d0 = p["LATCH_LANE0"]                                 # innermost lane, beyond the island edge
        d_l = lambda i: d0 + i * TP                           # lane i (0 = inner) distance from the island edge
        d_c = (d_l(0) + d_l(nl - 1)) / 2                      # ribbon centreline
        gL = Pt - LW                                          # gap between latches
        rL, hL = p["LATCH_LOOP_r"], p["LATCH_LOOP_H"]
        RL = (gL - 2 * p["LEAD"] - 2 * rL) / 2
        WrL = Wr(nl)
        assert rL > WrL / 2 + 0.3 and RL > WrL / 2 + 0.3, "latch loop too tight for the bundle"
        info_latch = dict(slack=2 * p["LEAD"] + math.pi * rL + 2 * hL + math.pi * RL - gL, rise=rL + hL + RL + WrL / 2 + d_c)
        for side, sgn, rows in (("top", -1, TOP_ROWS), ("bot", +1, BOT_ROWS)):
            tab_row, oth = rows
            S, U = (0, sgn), (1, 0)
            for k in range(1, N + 1):
                xt = E(k, tab_row)[0]
                y_e = E(k, tab_row)[1] + sgn * IR                 # island edge on this side
                yl = lambda i: y_e + sgn * d_l(i)
                latch = box(xt - LW / 2, min(y_e - sgn * 2.5, y_e + sgn * LH), xt + LW / 2, max(y_e - sgn * 2.5, y_e + sgn * LH))
                sew_pads.append(latch.buffer(-1.0).buffer(1.0))
                for dx in (-p["SEW_HOLE_DX"], p["SEW_HOLE_DX"]):
                    sew_holes.append((xt + dx, y_e + sgn * p["LATCH_HOLE_D"]))
                # this island's two traces take lanes 2(N-k) and 2(N-k)+1; the left vertical gets the outer lane
                xo = E(k, oth)[0]
                hs = 1 if xo > xt else -1
                x_oth = xt + hs * p["HOP_DX"]
                lane_tab, lane_oth = (2 * (N - k), 2 * (N - k) + 1) if hs < 0 else (2 * (N - k) + 1, 2 * (N - k))
                n_t, n_o = nch(k, tab_row), nch(k, oth)
                v_t = (xt, E(k, tab_row)[1] + sgn * p["VIA_OFF"])
                seg(v_t, (xt, yl(lane_tab)), n_t)
                v_o = (xo, E(k, oth)[1] + sgn * p["VIA_OFF"])
                p_o = (x_oth, E(k, tab_row)[1] + sgn * 3.0)       # under the tab-row pad, beside its via
                seg(v_o, p_o, n_o); seg(p_o, (x_oth, yl(lane_oth)), n_o)
                # horizontals across the latch: older traces full width, the new ones from their vertical
                x_in, x_out = xt - LW / 2, (xt + THW if k == N else xt + LW / 2)
                lanes_k = {}
                for j in range(1, k + 1):
                    hsj = 1 if E(j, oth)[0] > E(j, tab_row)[0] else -1
                    lt, lo = (2 * (N - j), 2 * (N - j) + 1) if hsj < 0 else (2 * (N - j) + 1, 2 * (N - j))
                    lanes_k[nch(j, tab_row)] = lt; lanes_k[nch(j, oth)] = lo
                for net, ln in lanes_k.items():
                    xs = x_in if net not in (n_t, n_o) else (xt if net == n_t else x_oth)
                    seg((xs, yl(ln)), (x_out, yl(ln)), net)
                if k == N:
                    for net, ln in lanes_k.items():
                        stubs.append((side, (x_out, yl(ln)), net))
                    continue
                # one serpentine to the next latch, bulging outward
                A = (xt + LW / 2, y_e + sgn * d_c)
                pcs, _ = hairpin(gL, rL, hL, +1, p["LEAD"])
                cl, T = to_global(pcs, A, U, S)
                ribbons.append(LineString([T(q) for q in sample(pcs, p["ARC_STEP"])]).buffer(WrL / 2, cap_style=2, join_style=1, quad_segs=24))
                for net, ln in lanes_k.items():
                    gp, _ = to_global(offset_pieces(pcs, (d_l(ln) - d_c)), A, U, S)
                    add_pieces(gp, net)
    for side, sgn, rows in ((() if p.get("LATCH_LOOPS") else (("top", -1, TOP_ROWS), ("bot", +1, BOT_ROWS)))):
        tab_row = rows[0]
        nlev = len(rows)
        y_edge = E(1, tab_row)[1] + sgn * IR                  # island extreme on this side
        y_in0 = y_edge + sgn * (PRE + 1.0)
        # level L bundle starts beyond the tallest loop of level L-1
        y_lv0 = [y_in0 + sgn * L * step for L in range(nlev)]
        ytr = [(lambda j, y0=y0: y0 + sgn * (EDGE + TW / 2 + (N - j) * TP)) for y0 in y_lv0]
        y_far = [y0 + sgn * band_in for y0 in y_lv0]
        y_hopA = y_edge + sgn * (PRE + 0.2)
        S, U = (0, sgn), (1, 0)
        for k in range(1, N + 1):
            xt = E(k, tab_row)[0]
            hs = 1 if E(k, rows[1])[0] > xt else -1
            tab = box(xt - THW, min(E(k, tab_row)[1], y_far[-1] + sgn * 0.6),
                      xt + THW, max(E(k, tab_row)[1], y_far[-1] + sgn * 0.6))
            tabs.append(tab)
            if LAT:
                y_e = E(k, tab_row)[1] + sgn * IR
                pad = box(xt - p["SEW_HW"], min(y_e - sgn * 2.5, y_e + sgn * FG), xt + p["SEW_HW"], max(y_e - sgn * 2.5, y_e + sgn * FG))
                sew_pads.append(pad.buffer(-1.0).buffer(1.0))   # rounded corners
                for dx in (-p["SEW_HOLE_DX"], p["SEW_HOLE_DX"]):
                    sew_holes.append((xt + dx, y_e + sgn * FG / 2))
            # level 0 (tab row): via straight out to its lane, then right
            n0 = nch(k, tab_row)
            v_in = (xt, E(k, tab_row)[1] + sgn * p["VIA_OFF"])
            seg(v_in, (xt, ytr[0](k)), n0); seg((xt, ytr[0](k)), (xt + THW, ytr[0](k)), n0)
            # level L >= 1: from its via under the pads to its hop column, F.Cu over the bundles inside it
            for L in range(1, nlev):
                row = rows[L]
                nL = nch(k, row)
                xh = xt + (hs if L % 2 else -hs) * p["HOP_DX"] * ((L + 1) // 2)
                ov = E(k, row)
                v_out = (ov[0], ov[1] + sgn * p["VIA_OFF"])
                p1 = (xh, E(k, tab_row)[1] + sgn * 3.0)
                y_hopB = y_far[L - 1] + sgn * 0.6
                # L >= 2 passes an inner row: keep to the island's convex side there (the notch is too narrow)
                wps = [(ov[0] + hs * 1.6, E(k, m)[1]) for m in rows[1:L]]
                pts = [v_out] + wps + [p1, (xh, y_hopA)]
                for a_, b_ in zip(pts[:-1], pts[1:]):
                    seg(a_, b_, nL)
                vias.append({"x": rnd((xh, y_hopA))[0], "y": rnd((xh, y_hopA))[1], "net": nL})
                seg((xh, y_hopA), (xh, y_hopB), nL, "F.Cu")
                vias.append({"x": rnd((xh, y_hopB))[0], "y": rnd((xh, y_hopB))[1], "net": nL})
                seg((xh, y_hopB), (xh, ytr[L](k)), nL); seg((xh, ytr[L](k)), (xt + THW, ytr[L](k)), nL)
            # older traces cross the tab straight
            for j in range(1, k):
                for L in range(nlev):
                    seg((xt - THW, ytr[L](j)), (xt + THW, ytr[L](j)), nch(j, rows[L]))
            if k == N:
                for j in range(1, k + 1):
                    for L in range(nlev):
                        stubs.append((side, (xt + THW, ytr[L](j)), nch(j, rows[L])))
                continue
            # one loop per level to the next tab
            for L in range(nlev):
                ys = [ytr[L](j) for j in range(1, (N if p.get("RIBBON_FULL") else k) + 1)]
                yc = (max(ys) + min(ys)) / 2
                A = (xt + THW, yc)
                pcs = []
                for i_ in range(NL):     # NL arches in series, each g/NL wide
                    sub, _ = hairpin(g / NL, p["LOOP_r"], p["LOOP_H"], +1, p["LEAD"])
                    pcs += [shift_piece(q, i_ * g / NL) for q in sub]
                cl, T = to_global(pcs, A, U, S)
                ribbons.append(LineString([T(q) for q in sample(pcs, p["ARC_STEP"])]).buffer(
                    (Wr(N) if p.get("RIBBON_FULL") else Wr(k)) / 2, cap_style=2, join_style=1, quad_segs=24))
                for j in range(1, k + 1):
                    gp, _ = to_global(offset_pieces(pcs, (ytr[L](j) - yc) * sgn), A, U, S)
                    add_pieces(gp, nch(j, rows[L]))
    # extents of the loop zones
    rb = unary_union(ribbons).bounds
    y_top_ext, y_bot_ext = rb[1], rb[3]

    # collector at the right end
    xt_top, xt_bot = E(N, 0)[0], E(N, R - 1)[0]
    collector = unary_union([
        islands[N],
        box(xt_top - THW, y_top_ext, x_max, E(N, 0)[1]),
        box(E(N, 1)[0], E(N, 0)[1], x_max, E(N, R - 1)[1]),
        box(xt_bot - THW, E(N, R - 1)[1], x_max, y_bot_ext + (0 if LAT else 1.0)),
    ])
    y_mid = (E(N, 0)[1] + E(N, R - 1)[1]) / 2
    pin_table = []
    if LAT:   # tail leaves sideways from the middle; the end block is routed all the way to J1
        if p.get("J1_MODEL"):
            jx, pin_table, j1y, j1_pads, j1_half, xb_extra = route_end_block_xbar(
                p, stubs, E(N, 0)[0], E(N, R - 1)[0], E(N, 0)[1], E(N, R - 1)[1], y_mid, x_max, seg, vias)
            x_tail_end = xb_extra["x_end"] + 1.0
        else:
            jx, pin_table, j1y = route_end_block(p, stubs, E(N, 0)[0], E(N, R - 1)[0], E(N, 0)[1], E(N, R - 1)[1], y_mid, x_max,
                                                 seg, vias)
            j1_pads, xb_extra = None, {}
            x_tail_end = jx + p["J1_COL_DX"] + p["J1_PAD"][0] / 2 + 1.0
        tail = box(x_max - 0.01, y_mid - p["TAIL_W"] / 2, x_tail_end, y_mid + p["TAIL_W"] / 2)
        tail_st = None                           # J1 sits on the back: its stiffener goes on the FRONT
        j1 = (jx, j1y, 0)
    else:
        tail = box(x_max - p["TAIL_W"], y_bot_ext + 0.99, x_max, y_bot_ext + 1.0 + p["TAIL_L"])
        tail_st = box(x_max - p["TAIL_W"], tail.bounds[3] - 8, x_max, tail.bounds[3])
        j1 = (x_max - p["TAIL_W"] / 2, tail.bounds[3] - 5, 0)
    # fold strips (no stiffener, only straight traces across them)
    y_top_edge, y_bot_edge = E(1, 0)[1] - IR, E(1, R - 1)[1] + IR
    fold_strips = [box(ox - 5, y_top_edge - FG - FL, x_max, y_top_edge - FG),
                   box(ox - 5, y_bot_edge + FG, x_max, y_bot_edge + FG + FL)] if FL else []
    yf_t, yf_b = y_top_edge - FG - FL / 2, y_bot_edge + FG + FL / 2
    fold_lines = [[(round(ox, 3), round(yf_t, 3)), (round(x_max, 3), round(yf_t, 3))],
                  [(round(ox, 3), round(yf_b, 3)), (round(x_max, 3), round(yf_b, 3))]] if FL else []

    board = unary_union(list(islands.values()) + tabs + sew_pads + ribbons + [collector, tail])
    board = board.buffer(0.2, join_style=1).buffer(-0.2, join_style=1).simplify(0.01, preserve_topology=True)
    if FL and p.get("MATCH_FOLD_HOLES"):
        # where a folded flap lands on a sewing hole: give the flap a matching hole (if its copper allows),
        # so the stitch goes through both layers; otherwise report it
        lines = [LineString([t["start"], t["end"]]) for t in tracks if t["type"] == "line"] + \
                [LineString([t["start"], t["mid"], t["end"]]) for t in tracks if t["type"] == "arc"]
        keep_out = p["SEW_HOLE_D"] / 2 + TW / 2 + 0.3
        extra, blocked = [], []
        for hx, hy in sew_holes:
            yf = yf_t if hy < (yf_t + yf_b) / 2 else yf_b
            m = Point(hx, 2 * yf - hy)
            if not board.intersects(m.buffer(p["SEW_HOLE_D"] / 2)):
                continue
            near = min(l.distance(m) for l in lines)
            if near > keep_out and board.buffer(-(p["SEW_HOLE_D"] / 2 + 0.4)).contains(m):
                extra.append((m.x, m.y))
            else:
                blocked.append((round(hx, 2), round(hy, 2)))
        sew_holes += extra
        print("sewing holes: %d matching holes added in folded flaps, %d blocked%s" % (len(extra), len(blocked), (": " + str(blocked)) if blocked else ""))
    hole_polys = [Point(h).buffer(p["SEW_HOLE_D"] / 2, quad_segs=16) for h in sew_holes]
    # end slab (collector) stays bare flex so it bends with the arm; island N and its tabs keep their stiffener
    if p.get("STIFF_MODE") == "discs":       # a disc behind each electrode + the sewing latches; the rest bends
        stiff_base = [Point(E(k, r)).buffer(p["STIFF_DISC_D"] / 2, quad_segs=24) for k in range(1, N + 1) for r in range(R)] + sew_pads
    else:
        stiff_base = list(islands.values()) + tabs + sew_pads
    stiff = unary_union(stiff_base + ([collector] if p.get("STIFF_END_BLOCK") else [])
                        + ([tail_st] if tail_st else []))
    if fold_strips:
        stiff = stiff.difference(unary_union(fold_strips).buffer(0.5))   # keep stiffener 0.5 mm clear of the fold
    stiff = stiff.intersection(board).buffer(-p["STIFF_INSET"], join_style=2)
    if hole_polys:   # stiffener gets matching holes, 0.2 mm larger all round
        stiff = stiff.difference(unary_union(hole_polys).buffer(0.2, quad_segs=16))
    if tail_st is None:   # back stiffener stops at the band end; the tail gets a front stiffener under J1
        stiff = stiff.difference(box(x_max, -1e4, 1e4, 1e4))
        stiff_front = tail.intersection(board).buffer(-p["STIFF_INSET"], join_style=2)
        if xb_extra.get("x_break"):     # front stiffener stops before the break line; the test field gets one on the back
            xbk = xb_extra["x_break"]
            stiff_front = stiff_front.intersection(box(-1e4, -1e4, xbk - 1.5, 1e4))
            stiff = unary_union([stiff, tail.intersection(board).buffer(-p["STIFF_INSET"], join_style=2)
                                 .intersection(box(xbk + 1.5, -1e4, 1e4, 1e4))])
    else:
        stiff_front = None

    for k in range(1, N + 1):
        for r in range(R):
            q = E(k, r)
            fps.append({"ref": f"E{R * (k - 1) + r + 1}", "x": round(q[0], 4), "y": round(q[1], 4), "rot": 0 if r in TOP_ROWS else 180})
    fps.append({"ref": "J1", "x": round(j1[0], 4), "y": round(j1[1], 4), "rot": j1[2]})

    info = dict(width=round(board.bounds[2] - board.bounds[0], 2), height=round(board.bounds[3] - board.bounds[1], 2),
                electrode_area_height=round((R - 1) * DY + 2 * IR, 1),
                loop_slack_mm=round(info_latch["slack"] if info_latch else NL * (2 * p["LEAD"] + math.pi * p["LOOP_r"] + 2 * p["LOOP_H"] + math.pi * R_) - g, 2),
                island_gap=round(min(islands[i].distance(islands[i + 1]) for i in range(1, N)), 2),
                folded_height=round(yf_b - yf_t + 2.0, 1) if FL else None,   # fold to fold + the two bends
                n_tracks=len(tracks), n_vias=len(vias))
    info["fold_lines"] = fold_lines
    info["pin_table"] = pin_table
    info["j1_pads"] = j1_pads if LAT else None
    if LAT and p.get("J1_MODEL"):
        info["parts"] = xb_extra.get("parts", [])
        info["test_pads"] = xb_extra.get("test_pads", [])
        info["break_lines"] = ([[[round(xb_extra["x_break"], 4), round(y_mid - p["TAIL_W"] / 2, 4)],
                                 [round(xb_extra["x_break"], 4), round(y_mid + p["TAIL_W"] / 2, 4)]]] if xb_extra.get("x_break") else [])
    info["sew_holes"] = [{"x": round(h[0], 4), "y": round(h[1], 4), "d": p["SEW_HOLE_D"]} for h in sew_holes]
    info["stiff_front"] = stiff_front
    return board, stiff, fps, tracks, vias, info, ribbons

def main():
    here = os.path.dirname(os.path.abspath(__file__))
    out = os.path.join(here, P["OUT_DIR"] or ("out_compact" if P["N_ROWS"] == 4 else "out_compact%d" % P["N_ROWS"])); os.makedirs(out, exist_ok=True)
    board, stiff, fps, tracks, vias, info, _ = build()
    if P.get("POST_BUILD"):                  # variant-specific additions (e.g. REF / DRL pads), see gen_32.py
        stiff = P["POST_BUILD"](P, board, stiff, fps, tracks, vias, info)
    bad = [k for t in tracks for k in ("start", "mid", "end") if k in t and not all(map(math.isfinite, t[k]))]
    ok = board.is_valid and not bad and board.geom_type == "Polygon"
    print("geometry check:", "OK" if ok else "PROBLEM - send me this output", "| tracks:", len(tracks), "| vias:", len(vias))
    sg = [stiff] if stiff.geom_type == "Polygon" else list(stiff.geoms)
    sf = info.pop("stiff_front")
    data = {"params": {k: v for k, v in P.items() if not callable(v)}, "info": info, "outline_rings": rings(board), "holes": info.pop("sew_holes"),
            "stiffener_polys": [[rnd(q) for q in g.exterior.coords] for g in sg],
            "stiffener_hole_rings": [[rnd(q) for q in h.coords] for g in sg for h in g.interiors],
            "footprints": fps, "tracks": tracks, "vias": vias, "fold_lines": info.pop("fold_lines"),
            "via_drill": P["VIA_DRILL"], "via_pad": P["VIA_PAD"],
            "track_width": P["TRACE_W"], "track_layer": "B.Cu"}
    data["pin_table"] = info.pop("pin_table")
    data["columns"] = P["COLUMNS"]
    data["rows"] = P["N_ROWS"]
    data["special_rows"] = P["SPECIAL_ROWS"]
    data["split_special"] = P["SPLIT_SPECIAL"]
    data["j1_pins"] = P["J1_PINS"]
    if sf is not None and not sf.is_empty:
        data["stiffener_front_polys"] = [[rnd(q) for q in g.exterior.coords] for g in ([sf] if sf.geom_type == "Polygon" else sf.geoms)]
    J = [f for f in fps if f["ref"] == "J1"][0]
    y_pair0 = J["y"] - (P["J1_PINS"] / 2 - 1) * P["J1_PITCH"] / 2
    jp = info.pop("j1_pads", None)
    data["j1_pads"] = jp or {str(q): [round(J["x"] + (P["J1_COL_DX"] if q % 2 else -P["J1_COL_DX"]), 4),
                                     round(y_pair0 + ((q - 1) // 2) * P["J1_PITCH"], 4)] for q in range(1, P["J1_PINS"] + 1)}
    if P.get("NET_NAMES"):
        data["net_names"] = {ch(k): v for k, v in P["NET_NAMES"].items()}
    for k_ in ("parts", "test_pads", "break_lines"):
        if info.get(k_) is not None:
            data[k_] = info.pop(k_)
    json.dump(data, open(os.path.join(out, "geometry.json"), "w"))
    if data["pin_table"]:
        with open(os.path.join(out, "J1_pin_table.csv"), "w") as fh:
            fh.write("pin,label\n")
            for pin, label in data["pin_table"]:
                fh.write(f"{pin},{label}\n")
        print("J1 pin table written:", os.path.join(os.path.basename(out), "J1_pin_table.csv"))
    try:
        import ezdxf
        for name, rs in (("outline.dxf", data["outline_rings"]), ("stiffener.dxf", data["stiffener_polys"])):
            doc = ezdxf.new(units=4); msp = doc.modelspace()
            for ring in rs:
                msp.add_lwpolyline([(x, -y) for x, y in ring], close=True)
            doc.saveas(os.path.join(out, name))
    except ImportError:
        print("ezdxf not installed: skipping DXF files")
    try:
        import matplotlib; matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        from matplotlib.patches import Polygon as MP, Circle
        fig, ax = plt.subplots(figsize=(14, 6), dpi=150)
        ax.add_patch(MP(list(board.exterior.coords), fc="#E8B04A", ec="#8A5A1A", lw=0.3))
        for h in board.interiors:
            ax.add_patch(MP(list(h.coords), fc="white", ec="#8A5A1A", lw=0.3))
        for gg in ([stiff] if stiff.geom_type == "Polygon" else stiff.geoms):
            ax.add_patch(MP(list(gg.exterior.coords), fc="#8A5A1A", alpha=0.25, ec="#3A2408", lw=0.3, ls="--"))
        for t in tracks:
            pts = [t["start"]] + ([t["mid"]] if "mid" in t else []) + [t["end"]]
            ax.plot([q[0] for q in pts], [q[1] for q in pts], color="#1F5FA8" if t["layer"] == "F.Cu" else "#6E3A08", lw=0.2)
        for f in fps:
            if f["ref"].startswith("E"):
                ax.add_patch(Circle((f["x"], f["y"]), 4.0, fc="#F2C66D", ec="#5A3A10", lw=0.4))
        for h in data["holes"]:
            ax.add_patch(Circle((h["x"], h["y"]), h["d"] / 2, fc="white", ec="#8A5A1A", lw=0.4))
        for (a, b) in data["fold_lines"]:
            ax.plot([a[0], b[0]], [a[1], b[1]], color="#C0392B", lw=0.8, ls=(0, (6, 3)))
        ax.set_aspect("equal"); ax.invert_yaxis(); ax.autoscale_view(); ax.axis("off")
        ax.set_title(f"{P['N_COLS'] * P['N_ROWS']}-electrode compact chevron flex: {info['width']} x {info['height']} mm", fontsize=9)
        fig.savefig(os.path.join(out, "preview.png"), bbox_inches="tight")
    except ImportError:
        print("matplotlib not installed: skipping preview.png")
    print(json.dumps(info, indent=1))

if __name__ == "__main__":
    main()
