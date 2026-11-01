# Stage 5a development notes (development machine: OpenFOAM v1912, 2 cores)

## 0. What we expected BEFORE the runs (written 2026-10-31 20:30, before any Stage 5a result)

Baseline (Stage 4 3D, phi = 1.10): RCI_HI 100 %, hottest inlet 21.8 C (end racks, top band), RTI 90.7 %.

1. **Airflow ratio.** RTI is fixed by the energy balance: RTI = (T_ret - 18)/12 with
   T_ret = 18 + (Q - m g H)/(phi m_rack cp) -> about 1/phi: 124 % (0.8), 110 % (0.9), 99 % (1.0),
   76 % (1.3). At phi < 1 the racks must draw (1 - phi) of their air from somewhere other than the
   tiles, i.e. recirculated exhaust: we expect the mean recirculation at the inlets to rise to
   at least 1 - phi (0.10 at 0.9, 0.20 at 0.8) and the hottest inlets (top of the end racks) to
   exceed 27 C at phi = 0.8. phi = 1.3 should bring every inlet to within a few tenths of 18 C
   and raise the bypass towards 1 - 1/1.3 = 0.23.
2. **Cold-aisle containment (CAC)** at phi = 1.10: inlets all at 18 C (the surplus leaks out of the
   door gaps); RTI unchanged (energy balance). At phi = 0.9 CAC must draw 10 % of the rack air
   through the 0.1 m door gaps from the room: we expect the shortfall to enter as warm room air at
   the ENDS of the cold aisle near the top (where the gaps are), so the end racks' top inlets warm,
   but less than without containment.
3. **Hot-aisle containment (HAC)** at phi = 1.10: the surplus supply air must leak into the hot aisle
   through the 0.1 m gaps under the ceiling, so bypass stays about 0.09; the room outside the hot
   aisles stays cool, so inlets near 18 C. At phi = 0.9 the room air is a mix of supply and exhaust
   leaking OUT of the hot aisle under the ceiling; we expect HAC to do worse than CAC at phi = 0.9,
   because the leak brings exhaust into the room the racks draw from.
4. **Missing blanking panels** (0.2 m gap through every rack at 1.3-1.5 m): the servers push air into
   the hot aisle, raising its pressure slightly above the cold aisle, so exhaust should flow BACK
   through the gaps into the cold aisle and the inlet band at 1.3-1.5 m should warm by 1-3 K.
5. **Hot rack** (A3 at 15 kW, three times the flow; cooling unchanged, room phi 0.92): rack A3 takes
   3x the air from its part of the cold aisle, more than the tiles in front of it supply, so it
   should draw exhaust over its own top and from its neighbours: the hottest inlets in the room,
   possibly above 27 C at the top of A3.
6. **Tracer vs temperature.** Where only two streams mix (supply and exhaust at the same exhaust
   temperature) the tracer recirculation r and the temperature estimate (T_in - 18)/(T_out - 18)
   must agree; they will differ where exhaust has cooled by mixing before it recirculates, which
   is the point of measuring r directly.

## 1. Runs

| item | what happened |
|---|---|
| tracer method | OpenFOAM's scalarTransport function object could not be tested: the development machine's OpenFOAM v1912 (Ubuntu package) stops with "error in IOstream sha1" as soon as ANY function object is listed in controlDict (tested with fieldMinMax too). The tracer is therefore solved afterwards in Python (s5a_02_tracer.py) on the window-averaged face fluxes and nut, which the collector now accumulates. |
| first 500 s results | conservation fine in every run (energy within 0.65 %); repeated baseline vs Stage 4 3D room 0.02 K RMS over the 100 inlet bands. |
| check C3 at 500 s | FAILED for three runs: phi = 1.0 (hottest band -0.85 K, room mean -0.24 K between the halves of 250-500 s), HAC (room mean still falling 21.55 -> 21.26 C over the window), HAC phi = 0.9 (hottest band +0.19 K, room still warming). Rule adopted then (before looking at what the longer runs give): such cases run to 1000 s and are averaged over 750-1000 s. On the development machine the three runs were continued from their 500 s fields (startFrom latestTime), which is the same calculation as running 1000 s from the start; their wall times and step counts are the sum of both parts. |
| check C3, first full run of the check | After the three continuations, the check also FAILED for the blanking case at 500 s: the hottest band (behind the gaps) differed by +0.20 K between the halves of 250-500 s. That band swings by about 1 K from frame to frame (batch standard error of its window mean 0.18 K), so this is probably noise rather than drift, but the 0.15 K rule was fixed in advance and is applied as it stands: the blanking case was also run to 1000 s (continued from its 500 s fields) and averaged over 750-1000 s, and `s5a_01` now lists it with the long cases. |
| run order | a slip in the development run queue (a pgrep pattern that matched the shell that launched it) stopped one queue early; phi = 1.3 was started by hand. No effect on results. |

## Independent review of Stage 5a (before delivery) and what changed

- Blanking panels: the gap cells of neighbouring racks touch, so the "gap" is one continuous 0.2 m slot along each row, open at the row ends; the text now says so. The racks have no fan pressure rise (fixed mass flow), so exhaust cannot be pushed back through the slot as in a real rack; the conclusion "hurts through bypass" is now limited to this rack model and listed as a limitation.
- Pressure behind the gap-flow explanation (development machine, one snapshot, not a time average): p_rgh of the baseline at t = 500 s, cells at 1.3-1.5 m along the racks (y 2.1-5.1 m): cold aisle (x 2.4-3.6 m) minus the hot-aisle cells next to the rack backs (x 0.9-1.2 and 4.8-5.1 m) = +0.67 Pa. Read straight from ~/dc_cfd_runs/s5a_base/500/p_rgh with the tracer script's mesh reader.
- Tracer: first-order upwinding on 10 cm cells adds numerical mixing of about |u| h / 2 (~0.05 m2/s at 1 m/s), more than nut over much of the room; the paper now says the tracer's mixing is partly numerical and the closure check tests the two simplifications together.
- The r vs r_T agreement is close to guaranteed with adiabatic walls and the same 12 K rise at every rack; the paper now says the tracer confirms the two-stream estimate here rather than correcting it, and that the identity check tests bookkeeping, not physics.
- "Hottest band" is defined as the hottest time-averaged band; where a limit is close the mean of the instantaneous hottest band is quoted too.
- Video captions: each panel's own averaging window is listed (panels are matched frame by frame and can show different simulated times); V5 now states that the HAC expectation was not borne out.
