# Stage 5b development runs (development machine)

Stage 5b finishes the design study: tile layouts and tile jets, a cooling-unit
failure (transient, video V7), three key cases repeated with the k-omega SST
model, and one of the two checks suggested by Stage 4b (a lumped rack in the
measured room). Everything below in "What we expect" was written BEFORE any
Stage 5b case was run.

## The cases

| case | change from the Stage 5a baseline (s5a_base, phi = 1.10) |
|---|---|
| s5b_jet50 | the same tile airflow through a 0.6 m wide strip down the middle of the cold aisle (half the tile area: jets twice as fast, about 2.1 m/s; the full tiles give about 1.0 m/s) |
| s5b_jet33 | the same through a 0.4 m strip (a third of the area: about 3.1 m/s) |
| s5b_tiles_mid | tiles only in front of racks 2-4 (none in front of the end racks), same airflow |
| s5b_tiles_hot | 20 % of the airflow leaves two tile-sized openings in the hot aisles beside the middle racks (misplaced tiles) |
| s5b_sst_base, s5b_sst_phi0.9, s5b_sst_cac_phi0.9 | s5a_base, s5a_phi0.9, s5a_cac_phi0.9 with k-omega SST |
| s5b_fail | from the end of s5a_base: one of the two cooling units stops at t = 0 (tile airflow halves, phi 1.10 -> 0.55; its return grille, returnVentB, passes no air); 300 s |
| s5b_fail_cac | the same from the end of s5a_cac (cold-aisle containment) |
| s5b_kuzay_open_lumped_h10cm, s5b_kuzay_closed_lumped_h10cm | the measured room of Stage 4b (10 cm) with each rack's servers lumped into one: its total airflow and heat drawn in and blown out evenly over the whole rack height |

The tile strips of s5b_jet50 and s5b_jet33 are a stand-in for perforated tiles
with a smaller open area: the same mass flow through a smaller area, so faster
jets with more momentum. Real perforated tiles make many small jets that merge
within a few tile widths; a 10 cm mesh cannot resolve them, and a single strip
of the same open area is the closest it can represent.

The second Stage 4b suggestion (the air layer along the rack fronts next to the
in-row cooler on a finer mesh) is NOT run: the 5 cm mesh of Stage 4b was
already the finest the laptop can comfortably afford (1.5 hours per case on six cores on the
laptop); halving the cells again would mean about 1.4 million cells, twice as many time steps and roughly a
day per case. It stays
a limitation.

## What we expect (written before the runs)

1. **Tile jets.** Faster jets carry the supply air higher before it slows, so
   the tops of the racks, starved in the baseline, should get more of it: the
   hottest band (baseline 21.75 C, at the top of an end rack) should fall with
   s5b_jet50. With s5b_jet33 the jet may overshoot the rack tops (part of the
   supply air going straight up into the room, raising the bypass), and a fast
   jet lowers the pressure beside it, which can starve the LOWEST servers of
   the racks next to it: we expect the bottom bands to warm, and possibly the
   hottest band to rise again. RTI cannot change (it is fixed by phi).
2. **Tiles only in the middle.** The end racks lose the supply air in front of
   them and must draw more air from round the row ends: the hottest band
   should rise (we guess by 2-4 K) at the end racks, and recirculation rise.
3. **Misplaced tiles in the hot aisles.** 20 % of the supply goes straight to
   the return grilles. The cold aisle then gets 0.8 x 1.10 = 0.88 of the rack
   airflow, so the inlets should look like the phi = 0.9 case (hottest band
   about 28 C), while RTI stays exactly the same as the baseline (90.7 %),
   because RTI is fixed by the TOTAL airflow. The bypass should rise by at
   least 0.2. This case shows a fault that RTI cannot see.
4. **SST.** Stage 4 found the turbulence model mattered little at the rack
   inlets, and Stage 4b found 0.46 K RMS between SST and realizable k-epsilon.
   We expect the hottest bands within about 1 K and the tracer recirculation
   within about 0.02 of the realizable runs, and no change in any conclusion
   (in particular, at phi = 0.9 with containment r should stay at its minimum,
   0.1, because that is mass conservation, not turbulence).
5. **Cooling-unit failure, open room.** With phi = 0.55 at least 45 % of the
   air entering the racks must be exhaust, whatever the flow does. If the room
   were well mixed, the inlets would settle near 18 + 12 x 0.45 / 0.55 = 27.8 C
   on average, and the return near 18 + 50 kW / (2.28 kg/s x 1005) = 39.8 C,
   approached with the room's air-change time of about 155 kg / 2.28 kg/s =
   70 s. The first inlet band should pass 27 C (the recommended limit) within
   about 30 s, at the top of an end rack, and pass 32 C (the A1 allowable
   limit) within one to two minutes. With returnVentB blocked, the exhaust of
   row B must cross over the cold aisle to reach returnVentA, so the tops of
   both rows should heat up.
6. **Cooling-unit failure with cold-aisle containment.** The shortfall (45 %
   of the rack airflow, about 1.9 kg/s) now enters through the 0.1 m door gaps
   at about 6 m/s, as room air. The room air heats up only as fast as the
   return does, so we expect the first band to pass 27 C LATER than in the
   open room, but all inlets to be more alike, and to be similar to or hotter
   than the open room by 300 s.
7. **Lumped racks in the measured room.** Stage 4b's model was too hot at
   slots 26-28 and too cold at slots 34 and 42, consistent with exhaust that
   rises inside the racks before it leaves. Spreading each rack's exhaust over
   its whole height should smooth the profile behind rack 3: we expect the
   shape error (RMS after removing the mean) to fall from about 2.6 K, and the
   mean error (bias, about -1.4 K at 10 cm, tied to the heat missing from the
   published inputs) to stay about the same.

## Rules fixed before the runs

* The steady cases use the Stage 5a rule: 500 s averaged over 250-500 s; if
  the two halves of the window differ by more than 0.15 K (check C3), the case
  runs to 1000 s and is averaged over 750-1000 s.
* The failure cases are not averaged: they are time series from t = 0, one
  frame per second.
* The "time to pass 27 C" is the first frame in which ANY inlet band passes
  27 C; the same for 32 C.

## What happened during the runs (development machine, one core per run)

* s5b_fail: 300 s in 35 min (3,502 time steps). s5b_fail_cac: 300 s in 137 min (16,113 time steps):
  the air entering the cold aisle through the 0.1 m door gaps at several m/s forces time steps about
  five times smaller (Courant number 2 on 10 cm cells).
* s5b_jet50 (8,281 steps for 500 s, faster jets -> smaller steps): the halves of the window differed by
  0.153 K in the hottest band, just over the 0.15 K limit -> run to 1000 s by the rule.
* s5b_jet33: far from settled at 500 s (room mean still falling by about 3 K across the window, from
  34 C at 250 s to 29 C at 500 s) -> run to 1000 s by the rule.
* s5b_tiles_mid: hottest band changed by 0.56 K between the halves -> run to 1000 s by the rule.
* On the development machine the continuations restart from the 500 s fields (the same calculation
  as running 1000 s from the start); s5b_01 now marks these cases as 1000 s cases for the laptop.
* s5b_tiles_hot: hottest band changed by 0.26 K between the halves -> run to 1000 s by the rule.
* s5b_sst_base: hottest band changed by 0.34 K between the halves -> run to 1000 s by the rule.
* s5b_sst_cac_phi0.9: hottest band changed by 0.66 K between the halves -> run to 1000 s by the rule. (s5b_sst_phi0.9 settled at 500 s: 0.14 K.)
* s5b_jet33 at 1000 s: still not settled (room mean fell from 31.6 C at 750 s to 30.0 C at 850 s, then stayed near 30.1 C; halves of 750-1000 s differ by 0.64 K in the room mean and 0.92 K in the hottest band). New rule, fixed before running further: such a case runs to 1500 s and is averaged over 1250-1500 s.
* s5b_tiles_hot at 1000 s: hottest band still differed by 0.43 K between the halves of 750-1000 s (room mean 0.02 K) -> queued for 1500 s, cancelled before it started under the first revision of C3, and finally run to 1500 s under the final revision (see below).

## Revision of the settling check (made during Stage 5b, after these runs)

The 0.15 K limit of check C3 is applied to the half-window difference of two quantities: the room-mean
temperature (smooth) and the hottest of the 100 inlet bands in each frame (which jumps between racks from
frame to frame). In several Stage 5b cases the batch-means standard error of the hottest band's window mean
is 0.1-0.3 K, so the difference of the two half-window means has a standard error of about twice that: a
0.15 K limit then fails or passes largely by chance, and running longer does not help.

First revision (rejected after the independent review): accept up to 0.15 K or 4 x the batch-means standard
error of the window mean. The review showed that a steady drift inflates that standard error, so a drift of
any size above about 0.3 K would pass (a simulated 3 K drift passed). It was replaced before release.

Final revision (in checks/check_stage5b.py, C3): accept a half-window difference up to 0.15 K, or up to 4 x
the standard error of the window mean estimated from 10 batch means of the residuals around a straight line
fitted over the window, whichever is larger. A drift no longer inflates the limit (the simulated 3 K drift
fails), while frame-to-frame jumps still widen it. Under this test, at 1000 s, s5b_tiles_hot (hottest band
-0.43 K, limit 0.31 K) and s5b_sst_cac_phi0.9 still failed, so both were run to 1500 s by the second rule
(s5b_jet33 had already been run to 1500 s because its room mean was still drifting). With the strict
0.15 K limit the hottest-band test would still fail for several cases at their final windows; the paper
lists them. All Stage 5a runs pass both the strict and the final test; the room-mean temperature passes the
strict test in every Stage 5a and 5b case.

Every window holds 126 frames (250 s); running longer moves the window later, it does not lengthen it.
A later window is not guaranteed to be closer to settled (the room mean of s5b_jet33 fell and then
levelled off), which is why each extended case is tested again.
