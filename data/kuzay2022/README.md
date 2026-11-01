# Measured data centre of Kuzay et al. (2022) — the data used in Stage 4b

**Source.** M. Kuzay, A. Dogan, S. Yilmaz, O. Herkiloglu, A. S. Atalay, A. Cemberci,
C. Yilmaz, E. Demirel, *Numerical and experimental dataset for an air-cooled data center*,
Zenodo, version 2 (2022), https://doi.org/10.5281/zenodo.7035829, licence
**CC BY 4.0** (reuse allowed with credit). Described in *Data in Brief* 45:108587 (2022),
https://doi.org/10.1016/j.dib.2022.108587; the room and its retrofit in *Case Studies in
Thermal Engineering* 36:102228 (2022), https://doi.org/10.1016/j.csite.2022.102228.

## raw/ — copied unchanged from their archives

| file | from | what it is |
|---|---|---|
| `netbotz_sensor_values_door_opened_temperature.txt` | data.tar.xz, `data/previousDesign/` | rack-3 ("Cabin 3") exhaust sensors at slots 20U-42U, one reading every 10 s, 3 June 2022 15:00-17:00 |
| `netbotz_sensor_values_door_closed_temperature.txt` | data.tar.xz, `data/retrofittedDesign/` | the same, 3 June 2022 12:40-14:40 |
| `inrow_cooler_sensor_door_opened.txt`, `..._closed.txt` | data.tar.xz | the in-row cooler's own readings (supply and return temperature, air flow, cooling output, lowest rack inlet temperature) over the same periods |
| `exhaust_temp_Plots.csv` | data.tar.xz, `data/Plots/*/` (both copies identical) | their processed exhaust averages for the two designs |
| `exhaust_temp_retrofittedDesign_case.csv` | experimentalScenarios.tar.xz, `retrofittedDesign/case/` | their processed averages for 31 May, 2 June and 3 June (one design) |
| `layout_previousDesign.csv`, `layout_retrofittedDesign.csv` | experimentalScenarios.tar.xz | every slot of the four racks: equipment, power (W) and air flow (m3/s) of the loaded servers |
| `settings_*`, `CRACConfigs_*` | experimentalScenarios.tar.xz | rack positions and U height; cooler flow 0.812 m3/s and supply 294.12 K |
| `their_case_retrofittedDesign/` | experimentalScenarios.tar.xz, `retrofittedDesign/case/` | five files of their OpenFOAM case, kept as evidence for statements in the paper (copied unchanged, except that the e-mail address in the job script is removed): `0_T` (adiabatic walls: zeroGradient), `0_p_rgh` (fixed p_rgh on the cooler's return), `momentumTransport` (k-omega SST), `controlDict` (their point probes 0.14 m behind the racks; buoyantPimpleFoam to 501 s), `job_script_v.s` (56 cores) |

The names "previous design" / "retrofitted design" are theirs; their file names call the two
states "door opened" / "door closed", and their two meshes differ by one full-height panel that
closes the open end of the hot aisle (found by `scripts/s4b_02_kuzay_geometry.py`).

## Made by scripts/s4b_01_kuzay_measurements.py

* `measured_exhaust_rack3.csv` — for each design and sensor: 2-hour mean, standard deviation
  of the readings, batch-means standard error of the mean, and the height we use in the model.
* `measured_cooler.csv` — the cooler's means and the heat its air carries away.

**Why the raw logs and not their processed CSVs.** Their processed two-design averages
differ from the means of the raw logs by up to 1.6 K (open) and 4.2 K (closed), and their
plotting script (`data/Plots/c2.py`) reads the two columns in the opposite order to their
headers. We could not tell from the files which period the processed values were averaged
over; the processed three-day file shows a day-to-day spread of 0.3-2.5 K. The raw logs are labelled unambiguously by design and
door state, so we use them, and we quote the day-to-day spread as the repeatability of a
"measured profile".
