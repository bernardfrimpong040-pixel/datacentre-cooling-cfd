# Stage 6 development notes (development machine)

Stage 6 builds a fast model of the rack inlet temperatures from the Stage 5
CFD cases, tests it against the CFD, and uses it for a sensitivity and
uncertainty analysis. No new CFD runs are needed: the fast model is built from
the time-averaged flows already saved by Stages 5a and 5b.

## The model in one paragraph

For one airflow pattern (one CFD case), give the exhaust of each rack its own
tracer and solve all ten on the case's time-averaged flow (s6_01_influence.py).
Because the transport equation is linear, the temperature carried by that flow
is the supply temperature plus each rack's exhaust temperature rise times its
tracer. Three small tables (inlet bands x racks, rack inlets x racks, return
grilles x racks) then give every inlet temperature for any rack powers, by
solving a 10 x 10 linear system (s6_02_surrogate.py). Between the open-room
cases at phi = 0.8, 0.9, 1.0, 1.1 and 1.3 the tables are interpolated linearly
in phi.

## What we expect (written before s6_02 and s6_03 were run; s6_01 had run)

1. Reproduction. Each case's own tables should reproduce its CFD inlet bands
   exactly as well as the Stage 5 closure check said (0.01-1.06 K RMS): it is
   the same averaged flow and the same mixing, now split into ten tracers.
2. Leave one out along phi. The flow changes smoothly between the airflow
   ratios except near phi = 1, where the room goes from surplus to shortfall.
   We expect errors of a few tenths of a kelvin RMS for phi = 1.1 (from 1.0
   and 1.3) and larger errors, maybe 0.5-1 K RMS and more in the hottest band,
   for phi = 0.9 and 1.0, whose neighbours are 0.2 apart.
3. Hot rack. The baseline tables know nothing about the change in the airflow
   pattern when A3's airflow is tripled, so the fast model should get the
   direction (warmer tops, the end racks hottest) but miss the magnitude by
   more than a kelvin at the end racks.
4. Sensitivity (phi 0.9-1.1, T_sup 17-19 C, rack powers +-20 %). We expect
   the airflow ratio to dominate the hottest inlet (first-order index above
   0.5), the supply temperature to come second (a 2 K range shifts every inlet
   by the same amount; its index is its share of the variance, perhaps
   0.1-0.3), and each rack's power to matter little on its own, except the
   end racks whose exhaust reaches the hottest inlets.
5. Uncertainty. The probability that the hottest inlet passes 27 C should rise
   from near 0 at phi0 = 1.1 to near 1 at phi0 = 0.9, with the steepest part
   between 0.95 and 1.0; adding the model error widens that transition.
