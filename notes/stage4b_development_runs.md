# Stage 4b development notes (development machine: OpenFOAM v1912, 2 cores)

## 0. What we expected BEFORE the runs (written 2026-10-31, before any result was looked at)

1. **Return temperature.** The walls are adiabatic, so all heat leaves through the cooler:
   T_ret = T_sup + Q / (m cp) = 20.97 + 1987 / (0.9744 x 1005) = 23.00 C (door open).
   The cooler measured 25.14 C (open) and 25.59 C (closed): the air carried away 4.1-4.5 kW,
   about twice the 2.0 kW of loaded servers in the layout file. We therefore EXPECT the model
   to be about 2-2.5 K too cold at the return and in the hot aisle generally, whatever the
   flow pattern. This is an input gap (heat the layout file does not list: switches, UPS,
   unloaded but powered equipment, lights, heat through the walls), not a flow error.
2. **Shape of the exhaust profile.** Each loaded server blows its own exhaust, so the model
   profile should peak at the slots of the hottest rack-3 servers: 27-28U (308-322 W, +8.8 K)
   and 35-36U (210 W, +9.2 K), with cooler air behind the closed slots 20-24U and 37-42U.
   The measured profile peaks at 34U and 38U, which is NOT where the loaded servers are;
   we expect a mismatch in the position of the peaks of about one server height (2U, 9 cm)
   or more, which our model (servers blowing straight back, no internal rack flow) cannot fix.
3. **Door.** Closing the hot-aisle end should warm the hot aisle slightly (less mixing with the
   rest of the room) and raise the exhaust sensors by a few tenths of a kelvin; the return
   temperature cannot change (energy balance). Measured: closed minus open is between
   -0.9 and +0.9 K, mean -0.07 K: within the day-to-day spread (0.3-2.5 K).
4. **Mesh and model.** The 10 cm mesh should agree with the 5 cm mesh to within ~1 K at the
   sensors; SST vs realizable k-eps differences of the same order (Stage 4 showed that the
   state of the air above the racks is sensitive to both).

## 1. Runs

| run | what happened |
|---|---|
| window (10 cm, 800 s, from 23 C) | mean exhaust over 150-200 s 25.92 C, 200-300 s 25.91, 300-400 s 25.91, 400-500 s 25.91, 500-624 s 25.89 C: settled by 150 s. First plan was 400 s / average 200-400 s; changed to 300 s / 150-300 s on this evidence, before any 5 cm result. |
| first 5 cm attempt (door open, 400 s) | stopped after 7 s simulated: the Courant-limited time step was 0.017-0.019 s (10 cm: 0.065 s) because of a thin fast layer (up to 4 m/s at 6 s) in the cells next to the rack front, running along rack 3 into the foot of the cooler jet. Restarted with the 300 s settings; SST moved to the 10 cm mesh to keep the cost down. |
| 5 cm runs | the development container restarted at about 06:15 (all processes killed). Both runs were resumed from their newest saved time (door open 42 s, door closed 4 s) with OpenFOAM's startFrom latestTime; nothing before 150 s is averaged, so the averages are unaffected. Their wall times in the cost table are the sum of both parts. |
| check C6 | its rule (10 cm vs 5 cm RMS difference at the sensors must be smaller than the 5 cm model-measurement RMS difference) was written into checks/check_stage4b.py at about 05:05, before any result was analysed (the first coarse results were looked at about 05:15). Expectation 4 above (meshes within ~1 K) was NOT met for the door-open case: 1.36 K RMS, 4.2 K at 42U (first geometry). |
| independent review (10:00) | found that the "door closed" room still had a 16 cm slot from the hot aisle to the cold side beside rack 1, because a full-height post present in BOTH of the authors' meshes (x' 2.77-2.95, y' 1.3-1.75) was missing; and that the cooler return started 3.6 cm too low. Both fixed (config row_end_post; return from slot 1) and ALL six runs repeated from scratch (10:25). The first-geometry results are kept in the scratch area only; they gave the same picture (bias -1.0 to -1.4 K, RMS 2.7-3.0 K). |
