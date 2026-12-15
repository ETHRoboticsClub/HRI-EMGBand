"""
gen_bias.py - 32 signal electrodes + one BIAS column, 10 mm electrodes, two versions.

    python gen_bias.py fold   -> out_fold/   version 1: loop strips fold behind the islands
    python gen_bias.py flat   -> out_flat/   version 2: nothing folds, one serpentine per gap and side,
                                              straight from latch to latch

Load either in KiCad with apply_in_kicad.py:  GEOM = r".../out_fold/geometry.json"  (or out_flat)

  * 9 islands x 4 electrodes: columns 1-4 = E1-E16, column 5 = BIAS (4 electrodes joined on the flex),
    columns 6-9 = E17-E32. Every signal electrode has its own trace -> monopolar or bipolar on the AFE side
  * 10 mm electrodes; rows 1+3 and rows 2+4 sit straight above each other, 20 mm apart (bipolar pairs);
    neighbouring rows 10 mm apart, offset 9 mm sideways (12.5 mm... 13.5 mm centre to centre)
  * stiffener: an 11 mm disc behind each electrode + the sewing latches; everything else bends
  * all loop ribbons as wide as the fullest one (bare polyimide around the traces)
  * J1 = Connector_PinHeader_1.27mm:PinHeader_2x20_P1.27mm_Vertical_SMD on the back of the tail
  * electrode footprint: pad 9.5 mm, via 5.4 mm from the pad centre (towards the loops)
"""
import csv, os, sys
import gen_compact as gc

VERSION = (sys.argv[1] if len(sys.argv) > 1 else "fold").lower()
assert VERSION in ("fold", "flat"), "use: python gen_bias.py fold   or   python gen_bias.py flat"

gc.P.update(
    N_COLS=9, N_ROWS=4, PITCH=24.0, ROW_PITCH=10.0, STAGGER=9.0,
    ISLAND_R=6.0, VIA_OFF=5.4, ELECTRODE_D=10.0,
    COLUMNS=["E", "E", "E", "E", "BIAS", "E", "E", "E", "E"],
    SPECIAL_ROWS=4, SPLIT_SPECIAL=False,          # the 4 BIAS electrodes share one net
    LOOPS_PER_GAP=2, RIBBON_FULL=True,
    STIFF_MODE="discs", STIFF_DISC_D=11.0,
    SEW_HOLE_DX=3.3,
    TAIL_W=34.0,
    # 32 signals + BIAS + 6 GND + SHIELD = 40 pins
    J1_PINS=40,
    J1_FIXED={6: "GND", 12: "GND", 18: "GND", 24: "GND", 30: "GND", 36: "GND", 40: "SHIELD"},
    OUT_DIR="out_" + VERSION,
)
if VERSION == "fold":
    gc.P.update(FLAT=False, LEAD_OUT=4.0, MATCH_FOLD_HOLES=True)
else:
    # one serpentine per gap and side, straight from latch to latch (your drawing)
    gc.P.update(FLAT=True, LATCH_LOOPS=True, MATCH_FOLD_HOLES=False, SEW_HOLE_DX=3.0)
    # J1 = Molex 505066-4222 (SlimStack 0.35 mm, 42 pins) to the ExG board's J24, pin map fixed by the AFE.
    # Rings per island: ring 1 = top electrode, ring 2 = third from the top (20 mm below ring 1),
    #                   ring 3 = second from the top, ring 4 = bottom (20 mm below ring 3).
    # Channel = ring 1 (P) - ring 2 (N), and ring 3 (P) - ring 4 (N): straight 20 mm pairs along the arm.
    AFE = {  # island: ((channel, P pin, N pin) for rings 1+2, (channel, P pin, N pin) for rings 3+4)
        1: (("B1", 13, 11), ("B8", 41, 39)), 2: (("B2", 17, 15), ("B7", 37, 35)),
        3: (("B3", 21, 19), ("B6", 33, 31)), 4: (("B4", 25, 23), ("B5", 29, 27)),
        6: (("A5", 26, 24), ("A1", 42, 40)), 7: (("A6", 22, 20), ("A2", 38, 36)),
        8: (("A7", 18, 16), ("A3", 34, 32)), 9: (("A8", 14, 12), ("A4", 30, 28)),
    }
    ROW_OF_RING = {1: 0, 2: 2, 3: 1, 4: 3}          # ring -> row from the top (0 = top)
    names, pmap = {}, {"BIAS": 9}
    for isl in range(1, 10):
        for r in range(4):
            names[4 * (isl - 1) + r + 1] = "BIAS"
    for isl, ((c12, p1, p2), (c34, p3, p4)) in AFE.items():
        for ring, nm, pin in ((1, c12 + "_P", p1), (2, c12 + "_N", p2), (3, c34 + "_P", p3), (4, c34 + "_N", p4)):
            names[4 * (isl - 1) + ROW_OF_RING[ring] + 1] = nm
            pmap[nm] = pin
    gc.P.update(J1_MODEL="molex_505066_42", J1_PINS=42, J1_FIXED={}, PIN_MAP=pmap, NET_NAMES=names, TAIL_W=42.0)
    # BIAS electrodes -> JP1 middle pad. Bridged 1-2 (as delivered): passive bias = ExG J24 pin 4 (BIAS, unipolar-supply
    # ExG; use 10 = AGND for the bipolar-supply ExG). Cut 1-2, bridge 2-3: through R1 330 kOhm to pin 9 (RLDOUT, DRL).
    # Break-off test field: every channel + BIAS on a 1.6 mm pad beyond a cut line.
    gc.P.update(BIAS_JUMPER={"passive_pin": 4, "drl_pin": 9}, TEST_PADS={"d": 1.6, "step": 1.6, "gap": 3.0})

if __name__ == "__main__":
    print("version:", VERSION)
    gc.main()
    out = os.path.join(os.path.dirname(os.path.abspath(__file__)), gc.P["OUT_DIR"])
    pin = {lab: int(p) for p, lab in list(csv.reader(open(os.path.join(out, "J1_pin_table.csv"))))[1:]}
    with open(os.path.join(out, "bipolar_pairs.csv"), "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["bipolar_ch", "island", "plus", "minus", "J1_plus", "J1_minus", "spacing"])
        n = 0
        for col, kind in enumerate(gc.P["COLUMNS"]):
            if kind != "E":
                continue
            if gc.P.get("NET_NAMES"):
                labs = [gc.P["NET_NAMES"][4 * col + r + 1] for r in range(4)]
            else:
                labs = [gc.label_of(4 * col + r + 1, gc.P["COLUMNS"], 4, 4, False) for r in range(4)]
            for a, b in ((0, 2), (1, 3)):
                n += 1
                w.writerow([n, col + 1, labs[a], labs[b], pin[labs[a]], pin[labs[b]], "20 mm along the arm"])
    print("bipolar pair table written:", os.path.join(gc.P["OUT_DIR"], "bipolar_pairs.csv"))
