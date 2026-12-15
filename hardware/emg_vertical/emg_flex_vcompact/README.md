# Vertical-island compact EMG flex (36 electrodes, Molex 505066-4222)
# with break-off test tabs and the bias jumper (JP1 + R1)

out_vcompact/geometry.json is ready to load (regenerate with `python gen_vcompact.py`;
TAB=False removes the tabs, BIAS_JUMPER=False removes JP1/R1).

Before loading:
* copy footprints/TestPad_1.6x2.6mm.kicad_mod into your emg_flex.pretty folder
* schematic: J1 pin 9 = RLDOUT, J1 pin 4 = BIAS_PASSIVE, bias electrodes = BIAS,
  JP1 = Jumper:SolderJumper_3_Open (pin1 BIAS_PASSIVE, pin2 BIAS, pin3 DRL_R),
  footprint Jumper:SolderJumper-3_P1.3mm_Open_Pad1.0x1.5mm
  R1 = 330k between DRL_R and RLDOUT, footprint Resistor_SMD:R_0603_1608Metric_Pad0.98x0.95mm_HandSolder

Load into the board in KiCad 10 (PCB Editor -> Tools -> Scripting Console), one stage at a time, saving after each:

    GEOM = r"/full/path/to/emg_flex_vcompact/out_vcompact/geometry.json"
    APPLY = r"/full/path/to/emg_flex_vcompact/apply_in_kicad.py"
    STAGE = "place";     exec(open(APPLY).read())
    STAGE = "outline";   exec(open(APPLY).read())
    STAGE = "stiffener"; exec(open(APPLY).read())
    STAGE = "tracks";    exec(open(APPLY).read())
    STAGE = "links";     exec(open(APPLY).read())
    STAGE = "tab";       exec(open(APPLY).read())

Bias jumper: JP1 is OPEN as delivered - bridge it with solder before use:
  pads 2-1 = passive bias (electrodes -> J1 pin 4, ExG "BIAS")
  pads 2-3 = driven right leg (electrodes -> R1 330k -> J1 pin 9, ExG "RLDOUT")
JP1 and R1 sit on the back on a small bump beside the connector strip, outside the ExG footprint,
with front stiffener behind them.

Break-off tabs: top = rings 1+2 + BIAS (17 pads), bottom = rings 3+4 (16 pads), live while the ExG is plugged in;
cut at CUT HERE when done.

Layers: User.1 = back stiffener (islands, tabs, test-pad areas), User.4 = front stiffener (behind J1 and JP1/R1).
J1 pin map: out_vcompact/J1_pin_table.csv. Channel pairs: bipolar_pairs.csv.
ExG placement (pin n on pin n): J24 face-down onto J1, J24 pin-1 end toward ring 1, ExG break-off edge facing the islands.
