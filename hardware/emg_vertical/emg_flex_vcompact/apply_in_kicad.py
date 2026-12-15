"""
apply_in_kicad.py - load out/geometry.json into the open board in KiCad 10's PCB Editor.

Run it from Tools -> Scripting Console:
    exec(open(r"C:/path/to/emg_flex_gen/apply_in_kicad.py").read())
(Use your own path; forward slashes work on Windows too.)

What it does:
  1. places every electrode by the NET on its pad, not by its reference (KiCad's E1 may sit
     on net E45 - that's fine). The column order is set in COLUMNS below; J1 by reference.
  2. draws the board outline and holes on Edge.Cuts
  3. draws stiffener polygons: back on User.1, front (under J1) on User.4
  4. draws every bridge track (lines + true arcs) on B.Cu with the right net

Run it on a board that has NO outline and NO bridge tracks yet. To re-run after changing
parameters, first delete Edge.Cuts, User.1 and the generated tracks (Edit -> Global Deletions).

Uses KiCad's SWIG Python bindings ("import pcbnew"). They still ship in KiCad 10 but are
deprecated and are removed in KiCad 11. For KiCad 11+, port this file to the
kicad-python IPC API; geometry.json stays the same.
"""
import json, os
import pcbnew

# Run one stage at a time to find what KiCad dislikes. In the console:
#     STAGE = "place";     exec(open(r".../apply_in_kicad.py").read())
#     STAGE = "outline";   exec(...)
#     STAGE = "stiffener"; exec(...)
#     STAGE = "tracks";    exec(...)
# Save the board (Cmd+S) after each stage. Without STAGE set, all four run.
STAGE = globals().get("STAGE", "all")
STIFF_AS_LINES = globals().get("STIFF_AS_LINES", False)   # True = outline-only stiffeners (no filled polygons)
def want(s):
    return STAGE in ("all", s)

def add(item):
    """Add to the board and make sure Python never frees it afterwards."""
    board.Add(item)
    try:
        item.thisown = False
    except Exception:
        pass

# exec() doesn't tell the script where it lives, so say where geometry.json is:
#     GEOM = r"/Users/you/Documents/electrode-array/out_chevron/geometry.json"
# Never use SystemExit here: inside KiCad's console it quits KiCad.
GEOM = globals().get("GEOM")
if not GEOM:
    here = os.path.dirname(os.path.abspath(__file__)) if "__file__" in globals() else os.getcwd()
    for cand in (os.path.join(here, "out_chevron", "geometry.json"), os.path.join(here, "out", "geometry.json")):
        if os.path.exists(cand):
            GEOM = cand
            break
if not GEOM or not os.path.exists(GEOM):
    raise RuntimeError("geometry.json not found. First run:  GEOM = r\"/full/path/to/out_chevron/geometry.json\"")
print("using", GEOM)

board = pcbnew.GetBoard()
mm = pcbnew.FromMM

def V(p):
    return pcbnew.VECTOR2I(mm(p[0]), mm(p[1]))

with open(GEOM) as fh:
    g = json.load(fh)

# ---------------------------------------------------------------- 1. footprints
import re
print("stage:", STAGE)

# Column order around the band, left (column 1) to right (column 14, next to the connector).
# "E" = four signal electrodes numbered on from the previous E column, top row first;
# any other word = all four electrodes of that column sit on that net.
# This matches the schematic: E1-E4, E5-E8, E9-E12, REF, E13-E16 ... E33-E36, BIAS, E37-E40 ... E45-E48
COLUMNS = ["E", "E", "E", "REF", "E", "E", "E", "E", "E", "E", "BIAS", "E", "E", "E"]
COLUMNS = g.get("columns", COLUMNS)          # the generator's column order wins
ROWS = g.get("rows", 4)                      # 5 rows: E1-E5, E6-E10 ... per signal column, top row first
print("rows per column:", ROWS, "| electrodes:", ROWS * len(COLUMNS), "| J1 pins:", g.get("j1_pins", len(g.get("j1_pads", {}))))

SPECIAL_ROWS = g.get("special_rows", ROWS)   # rows of the REF/BIAS columns that are REF/BIAS; rows below are signals
SPLIT = g.get("split_special", False)        # True: REF1-REF4 / BIAS1-BIAS4, one net per electrode

def wanted_net(pos):                      # pos = generator position 1..ROWS*14 (same rule as gen_compact.label_of)
    col, row = (pos - 1) // ROWS, (pos - 1) % ROWS
    kind = COLUMNS[col]
    if kind != "E":
        if row < SPECIAL_ROWS:
            return kind + (str(row + 1) if SPLIT else "")
        n_sig = sum(1 for c in COLUMNS if c == "E") * ROWS
        i = sum(1 for c in COLUMNS[:col] if c != "E")
        return "E%d" % (n_sig + i * (ROWS - SPECIAL_ROWS) + (row - SPECIAL_ROWS) + 1)
    sig_col = sum(1 for c in COLUMNS[:col] if c == "E")
    return "E%d" % (sig_col * ROWS + row + 1)

def pad_net(fp):
    for pad in fp.Pads():
        if pad.GetNetname():
            return pad.GetNetname().lstrip("/")
    return ""

pool = {}                                  # net -> footprints still to place
for fp in board.GetFootprints():
    if fp.GetReference().startswith("J"):
        continue
    pool.setdefault(pad_net(fp), []).append(fp)
for lst in pool.values():                  # REF/BIAS: take them in reference order
    lst.sort(key=lambda f: f.GetReference())

import math
placed, missing, via_problems = set(), [], []
fp_j1 = None
for f in (g["footprints"] if want("place") else []):
    m = re.match(r"^E(\d+)$", f["ref"])
    if f.get("net"):                         # extra electrode with a fixed net (REF / DRL pads on the end slab)
        m = True
        net = f["net"]
        fp = pool.get(net, []).pop(0) if pool.get(net) else None
        label = "%s pad (%s)" % (f["ref"], net)
    elif m:
        net = wanted_net(int(m.group(1)))
        fp = pool.get(net, []).pop(0) if pool.get(net) else None
        label = "position %s (%s)" % (m.group(1), net)
    else:
        fp = board.FindFootprintByReference(f["ref"])
        label = f["ref"]
    if fp is None:
        missing.append(label)
        continue
    fp.SetOrientationDegrees(f["rot"])
    fp.SetPosition(V((f["x"], f["y"])))
    if m:
        # put the electrode PAD (largest pad) on the target, wherever the footprint origin is
        big = max(fp.Pads(), key=lambda q: q.GetBoundingBox().GetWidth() * q.GetBoundingBox().GetHeight())
        bp = big.GetPosition()
        fp.Move(pcbnew.VECTOR2I(mm(f["x"]) - bp.x, mm(f["y"]) - bp.y))
        # the generated trace starts VIA_OFF mm from the pad centre, toward the loops: is there a via pad there?
        vo = g["params"].get("VIA_OFF", 4.4)
        want_via = (f["x"], f["y"] + (-vo if f["rot"] == 0 else vo))
        thru = [q for q in fp.Pads() if q.GetDrillSize().x > 0]
        if not thru:
            via_problems.append(fp.GetReference() + ": no via pad")
        else:
            d = min(math.hypot(q.GetPosition().x / 1e6 - want_via[0], q.GetPosition().y / 1e6 - want_via[1]) for q in thru)
            if d > 0.05:
                via_problems.append("%s: via %.2f mm from where the trace starts" % (fp.GetReference(), d))
    if f["ref"] == "J1" and g.get("j1_pads"):
        fp_j1 = fp
    placed.add(fp.GetReference())
def j1_fits(fp, pads):
    worst = 0.0
    for num, (x, y) in pads.items():
        pd = fp.FindPadByNumber(num)
        if pd is None:
            return 99.0
        q = pd.GetPosition()
        worst = max(worst, math.hypot(q.x / 1e6 - x, q.y / 1e6 - y))
    return worst

if fp_j1 is not None:
    pads = g["j1_pads"]
    flip_err = ""
    if not fp_j1.IsFlipped():
        cands = [True]
        for name in ("FLIP_DIRECTION_LEFT_RIGHT", "FLIP_DIRECTION"):
            obj = getattr(pcbnew, name, None)
            if obj is not None:
                cands.append(getattr(obj, "LEFT_RIGHT", obj))
        for arg in cands:
            try:
                fp_j1.Flip(fp_j1.GetPosition(), arg)
                if fp_j1.IsFlipped():
                    break
            except Exception as e:
                flip_err = str(e).splitlines()[0][:120]
    best = None
    if fp_j1.IsFlipped():
        cx = (pads["1"][0] + pads["2"][0]) / 2
        cy = (pads["1"][1] + pads[str(len(pads))][1]) / 2
        for rot in (0, 90, 180, 270):
            fp_j1.SetOrientationDegrees(rot)
            fp_j1.SetPosition(V((cx, cy)))
            # snap: move so pin 1 sits exactly on its spot, then measure the rest
            q1 = fp_j1.FindPadByNumber("1").GetPosition()
            fp_j1.Move(pcbnew.VECTOR2I(mm(pads["1"][0]) - q1.x, mm(pads["1"][1]) - q1.y))
            err = j1_fits(fp_j1, pads)
            if best is None or err < best[0]:
                best = (err, rot)
        fp_j1.SetOrientationDegrees(best[1]); fp_j1.SetPosition(V((cx, cy)))
        q1 = fp_j1.FindPadByNumber("1").GetPosition()
        fp_j1.Move(pcbnew.VECTOR2I(mm(pads["1"][0]) - q1.x, mm(pads["1"][1]) - q1.y))
    if not fp_j1.IsFlipped():
        print("J1: could not flip it to the back (%s) - select J1, press F, then run STAGE = 'place' again" % flip_err)
    elif best[0] > 0.05:
        print("J1: its pads don't match the expected 2x%d 1.27 mm SMD header (off by %.2f mm) - is the J1 footprint the right size? send me a screenshot" % (len(pads) // 2, best[0]))
    else:
        print("J1: on the back, every pad where its trace ends")
    # does the schematic already use the new pin order?
    wrong = []
    for pin, label in g.get("pin_table", []):
        pd = fp_j1.FindPadByNumber(str(pin))
        have = pd.GetNetname().lstrip("/") if pd else "?"
        if have != label:
            wrong.append("pin %d: is %s, should be %s" % (pin, have or "(none)", label))
    print("J1 pin labels:", "match the table" if not wrong else "%d differ, e.g. %s" % (len(wrong), wrong[:3]))

# ---------------------------------------------------------------- extra parts on the back (JP1, R1)
def _flip_back(fp):
    if fp.IsFlipped():
        return True
    cands = [True]
    for name in ("FLIP_DIRECTION_LEFT_RIGHT", "FLIP_DIRECTION"):
        obj = getattr(pcbnew, name, None)
        if obj is not None:
            cands.append(getattr(obj, "LEFT_RIGHT", obj))
    for arg in cands:
        try:
            fp.Flip(fp.GetPosition(), arg)
            if fp.IsFlipped():
                return True
        except Exception:
            pass
    return fp.IsFlipped()

if want("place") and g.get("parts"):
    byref = {fp.GetReference(): fp for fp in board.GetFootprints()}
    for prt in g["parts"]:
        fp = byref.get(prt["ref"])
        if fp is None:
            print("%s: not on the board - add it to the schematic (footprint %s) and press F8" % (prt["ref"], prt["footprint"]))
            continue
        if not _flip_back(fp):
            print("%s: could not flip it to the back - select it, press F, run STAGE = 'place' again" % prt["ref"])
            continue
        pads = prt["pads"]; ref1 = sorted(pads)[0]
        best = None
        for rot in (0, 90, 180, 270):
            fp.SetOrientationDegrees(rot)
            fp.SetPosition(V((prt["x"], prt["y"])))
            pd = fp.FindPadByNumber(ref1)
            if pd is None:
                break
            q = pd.GetPosition()
            fp.Move(pcbnew.VECTOR2I(mm(pads[ref1][0]) - q.x, mm(pads[ref1][1]) - q.y))
            err = j1_fits(fp, pads)
            if best is None or err < best[0]:
                best = (err, rot)
        if best is None:
            print("%s: footprint has no pad %s - use %s" % (prt["ref"], ref1, prt["footprint"]))
            continue
        fp.SetOrientationDegrees(best[1]); fp.SetPosition(V((prt["x"], prt["y"])))
        q = fp.FindPadByNumber(ref1).GetPosition()
        fp.Move(pcbnew.VECTOR2I(mm(pads[ref1][0]) - q.x, mm(pads[ref1][1]) - q.y))
        placed.add(prt["ref"])
        for fld in (fp.Reference(), fp.Value()):
            fld.SetLayer(pcbnew.B_Fab)
        bad_net = [k for k, n in prt["pad_nets"].items()
                   if fp.FindPadByNumber(k) is None or fp.FindPadByNumber(k).GetNetname().lstrip("/") != n]
        if best[0] > 0.05:
            print("%s: pads off by %.2f mm - is the footprint %s?" % (prt["ref"], best[0], prt["footprint"]))
        else:
            print("%s: on the back, pads where the traces end%s" % (prt["ref"],
                  "" if not bad_net else " - but pad nets differ on pad(s) %s, check the schematic labels" % bad_net))

if want("place"):
    unplaced = sorted(fp.GetReference() for fp in board.GetFootprints() if fp.GetReference() not in placed)
    print("placed:", len(placed), "| empty positions:", missing or "none")
    print("not placed by the script:", unplaced or "none")
    print("electrode via check:", "OK" if not via_problems else "%d problems, e.g. %s" % (len(via_problems), via_problems[:3]))

# ---------------------------------------------------------------- 2. outline + holes
def seg(a, b, layer, width=0.05):
    s = pcbnew.PCB_SHAPE(board)
    s.SetShape(pcbnew.SHAPE_T_SEGMENT)
    s.SetStart(V(a)); s.SetEnd(V(b))
    s.SetLayer(layer); s.SetWidth(mm(width))
    add(s)

n_seg = 0
for ring in (g["outline_rings"] if want("outline") else []):
    for a, b in zip(ring[:-1], ring[1:]):
        if a != b:
            seg(a, b, pcbnew.Edge_Cuts); n_seg += 1
for h in (g["holes"] if want("outline") else []):
    c = pcbnew.PCB_SHAPE(board)
    c.SetShape(pcbnew.SHAPE_T_CIRCLE)
    c.SetCenter(V((h["x"], h["y"])))
    c.SetEnd(V((h["x"] + h["d"] / 2, h["y"])))
    c.SetLayer(pcbnew.Edge_Cuts); c.SetWidth(mm(0.05))
    add(c)
if want("outline"):
    print("outline segments:", n_seg, "holes:", len(g["holes"]))

# ---------------------------------------------------------------- 3. stiffeners on User.1
if want("stiffener"):
    for poly in g["stiffener_polys"]:
        if STIFF_AS_LINES:
            for a_, b_ in zip(poly[:-1], poly[1:]):
                if a_ != b_:
                    seg(a_, b_, pcbnew.User_1)
            continue
        sps = pcbnew.SHAPE_POLY_SET()
        sps.NewOutline()
        for x, y in poly[:-1]:
            sps.Append(mm(x), mm(y))
        s = pcbnew.PCB_SHAPE(board)
        s.SetShape(pcbnew.SHAPE_T_POLY)
        s.SetPolyShape(sps)
        s.SetFilled(True)
        s.SetLayer(pcbnew.User_1); s.SetWidth(mm(0.05))
        add(s)
    print("stiffener polygons:", len(g["stiffener_polys"]), "(as lines)" if STIFF_AS_LINES else "")
    # holes in the stiffener: drawn as closed outlines on User.1 over the filled shapes
    for ring in g.get("stiffener_hole_rings", []):
        for a_, b_ in zip(ring[:-1], ring[1:]):
            if a_ != b_:
                seg(a_, b_, pcbnew.User_1)
    if g.get("stiffener_hole_rings"):
        print("stiffener holes outlined on User.1:", len(g["stiffener_hole_rings"]), "- note on the order: stiffener has holes as drawn")
    # front stiffener (under J1, which sits on the back) on User.4
    for poly in g.get("stiffener_front_polys", []):
        sps = pcbnew.SHAPE_POLY_SET()
        sps.NewOutline()
        for x, y in poly[:-1]:
            sps.Append(mm(x), mm(y))
        s = pcbnew.PCB_SHAPE(board)
        s.SetShape(pcbnew.SHAPE_T_POLY)
        s.SetPolyShape(sps)
        s.SetFilled(True)
        s.SetLayer(pcbnew.User_4); s.SetWidth(mm(0.05))
        add(s)
    if g.get("stiffener_front_polys"):
        print("front stiffener on User.4:", len(g["stiffener_front_polys"]), "(back stiffener on User.1 already stops at the band end)")
    for a_, b_ in g.get("fold_lines", []):          # fold lines on User.2 (assembly drawing)
        seg(a_, b_, pcbnew.User_2, 0.15)
    if g.get("fold_lines"):
        print("fold lines on User.2:", len(g["fold_lines"]))

# ---------------------------------------------------------------- 4. bridge tracks
layer = pcbnew.B_Cu if g.get("track_layer", "B.Cu") == "B.Cu" else pcbnew.F_Cu
width = mm(g["track_width"])
nets, no_net = {}, set()

def find_net(name):
    if name in nets:
        return nets[name]
    m = re.match(r"^CH0*(\d+)$", name)
    real = wanted_net(int(m.group(1))) if m else name
    n = board.FindNet(real) or board.FindNet("/" + real)   # local labels get a "/" prefix
    if n is None:
        no_net.add(real)
    nets[name] = n
    return n

count = 0
LAYERS = {"B.Cu": pcbnew.B_Cu, "F.Cu": pcbnew.F_Cu}
for t in (g["tracks"] if want("tracks") else []):
    if t["type"] == "line":
        tr = pcbnew.PCB_TRACK(board)
    else:
        tr = pcbnew.PCB_ARC(board)
        tr.SetMid(V(t["mid"]))
    tr.SetStart(V(t["start"])); tr.SetEnd(V(t["end"]))
    tr.SetWidth(mm(t["width"]) if "width" in t else width); tr.SetLayer(LAYERS.get(t.get("layer"), layer))
    n = find_net(t["net"])
    if n is not None:
        tr.SetNet(n)
    add(tr)
    count += 1
if want("tracks"):
    print("tracks drawn:", count, "| nets not found:", sorted(no_net) or "none")

# ---------------------------------------------------------------- 5. hop vias (compact board only)
nv = 0
for v in (g.get("vias", []) if want("tracks") or want("vias") else []):
    via = pcbnew.PCB_VIA(board)
    via.SetPosition(V((v["x"], v["y"])))
    via.SetDrill(mm(g.get("via_drill", 0.3)))
    try:
        via.SetWidth(mm(g.get("via_pad", 0.55)))
    except TypeError:                      # newer API takes a layer as well
        via.SetWidth(pcbnew.F_Cu, mm(g.get("via_pad", 0.55)))
    n = find_net(v["net"])
    if n is not None:
        via.SetNet(n)
    add(via)
    nv += 1
if nv:
    print("vias placed:", nv, "- tent them: select all vias, Properties, untick both mask openings")

# ---------------------------------------------------------------- 6. pad-to-via links (STAGE = "links")
# each electrode footprint has a big SMD pad (front) and a small via pad, both pad 1, 0.4 mm apart:
# join them with a short front-copper track (it sits under the coverlay, outside the pad opening)
if STAGE == "links":
    nl = 0
    for fp in board.GetFootprints():
        pads = list(fp.Pads())
        thru = [q for q in pads if q.GetDrillSize().x > 0]
        smd = [q for q in pads if q.GetDrillSize().x == 0]
        if len(pads) != 2 or len(thru) != 1 or len(smd) != 1:
            continue
        big, via_pad = smd[0], thru[0]
        tr = pcbnew.PCB_TRACK(board)
        tr.SetStart(big.GetPosition()); tr.SetEnd(via_pad.GetPosition())
        tr.SetWidth(mm(0.3)); tr.SetLayer(pcbnew.F_Cu)
        tr.SetNet(big.GetNet())
        add(tr)
        nl += 1
    print("pad-to-via links drawn:", nl)

# ---------------------------------------------------------------- 7. break-off test tabs (STAGE = "tab")
# one solder pad per electrode line on the tabs, as board-only footprints TP1.. (no schematic symbol needed),
# pad labels and the cut line on the front silkscreen
def _set_board_only(fp):
    for name in ("SetBoardOnly", "SetExcludedFromBOM", "SetExcludedFromPosFiles"):
        try:
            getattr(fp, name)(True)
        except Exception:
            pass
    try:
        a = pcbnew.FP_SMD
        for flag in ("FP_BOARD_ONLY", "FP_EXCLUDE_FROM_BOM", "FP_EXCLUDE_FROM_POS_FILES"):
            a |= getattr(pcbnew, flag, 0)
        fp.SetAttributes(a)
    except Exception:
        pass

def _pad_shape_size(pad, w, h):
    try:
        pad.SetShape(pcbnew.PAD_SHAPE_RECT); pad.SetSize(V((w, h)))
    except TypeError:                        # KiCad 9+: per-layer padstack API
        pad.SetShape(pcbnew.F_Cu, pcbnew.PAD_SHAPE_RECT); pad.SetSize(pcbnew.F_Cu, V((w, h)))

if STAGE == "tab":
    n_tp = 0
    existing = {fp.GetReference() for fp in board.GetFootprints()}
    if any(r.startswith("TP") for r in existing):
        print("TP pads already on the board - delete them first if you want to redraw the tabs")
    else:
        for i, tp in enumerate(g.get("tab_pads", [])):
            fp = pcbnew.FOOTPRINT(board)
            fp.SetReference("TP%d" % (i + 1)); fp.SetValue(tp["net"])
            fp.SetFPID(pcbnew.LIB_ID("emg_flex", "TestPad_1.6x2.6mm"))
            fp.SetPosition(V((tp["x"], tp["y"])))
            _set_board_only(fp)
            pad = pcbnew.PAD(fp)
            pad.SetAttribute(pcbnew.PAD_ATTRIB_SMD)
            _pad_shape_size(pad, tp["w"], tp["h"])
            ls = pad.SMDMask()
            try:
                ls.RemoveLayer(pcbnew.F_Paste)
            except Exception:
                pass
            pad.SetLayerSet(ls)
            pad.SetNumber("1")
            fp.Add(pad)
            pad.SetPosition(V((tp["x"], tp["y"])))
            n = find_net(tp["net"])
            if n is not None:
                pad.SetNet(n)
            for fld in (fp.Reference(), fp.Value()):
                fld.SetVisible(False); fld.SetLayer(pcbnew.F_Fab)
            add(fp)
            n_tp += 1
        for t in g.get("tab_texts", []):
            tx = pcbnew.PCB_TEXT(board)
            tx.SetText(t["text"]); tx.SetPosition(V((t["x"], t["y"]))); tx.SetLayer(pcbnew.F_SilkS)
            tx.SetTextSize(V((t["size"], t["size"]))); tx.SetTextThickness(mm(0.15))
            if t.get("angle"):
                tx.SetTextAngle(pcbnew.EDA_ANGLE(t["angle"], pcbnew.DEGREES_T))
            if t.get("just") == "left":
                tx.SetHorizJustify(pcbnew.GR_TEXT_H_ALIGN_LEFT)
            elif t.get("just") == "right":
                tx.SetHorizJustify(pcbnew.GR_TEXT_H_ALIGN_RIGHT)
            add(tx)
        for a_, b_ in g.get("cut_lines", []):
            seg(a_, b_, pcbnew.F_SilkS, 0.2)
        print("tab pads placed:", n_tp, "| labels:", len(g.get("tab_texts", [])), "| cut lines:", len(g.get("cut_lines", [])),
              "| nets not found:", sorted(no_net) or "none")

pcbnew.Refresh()
print("done - now run DRC")
