"""
s4b_01_kuzay_measurements.py  --  Stage 4b, step 1: turn the raw sensor logs of
Kuzay et al. (2022) into the measured numbers our model is compared with.

Input (in data/kuzay2022/raw/, copied unchanged from their open dataset,
Zenodo 10.5281/zenodo.7035829, CC BY 4.0 licence):
  netbotz_sensor_values_door_opened_temperature.txt   rack-3 exhaust, "previous design"
  netbotz_sensor_values_door_closed_temperature.txt   rack-3 exhaust, "retrofitted design"
  inrow_cooler_sensor_door_opened.txt / ..._closed.txt the in-row cooler's own sensors
  exhaust_temp_retrofittedDesign_case.csv             their processed averages for 3 days
Each log line is one reading every 10 s, written as a Python dictionary:
  {'2022-06-03 12:40:00': [{'Temperature (Cabin 3 - Back - 34U)': 32.8}, ...]}

What it computes, for each design (door opened / door closed):
  * for each of the 12 exhaust sensors: the mean over the 2-hour log, the
    standard deviation of the readings, and the standard error of the mean
    by batch means (the readings 10 s apart are correlated, as in Stage 4);
  * the cooler's supply and return temperatures, air flow and cooling output,
    and the heat the air carries away, m cp (T_return - T_supply);
  * the day-to-day spread of the processed averages (31 May, 2 and 3 June),
    which is a better guide to how repeatable a "measured profile" is than the
    scatter within one 2-hour log;
  * how far their processed two-design averages (exhaust_temp_Plots.csv)
    are from our raw-log means.

Output:
  data/kuzay2022/measured_exhaust_rack3.csv
  data/kuzay2022/measured_cooler.csv
  results/stage4b/measurements.json

Run time: about 1 second.
"""

import ast
import csv
import json
import math
import re
from pathlib import Path

import numpy as np

PROJECT_DIR = Path(__file__).resolve().parent.parent
RAW = PROJECT_DIR / "data" / "kuzay2022" / "raw"
OUT = PROJECT_DIR / "results" / "stage4b"
GEOM = json.loads((PROJECT_DIR / "config" / "kuzay_room.json").read_text())

# The two states of the room, with the names used in their files
DESIGNS = {"open": {"label": "previous design (hot-aisle door open)", "files": "opened"},
           "closed": {"label": "retrofitted design (hot-aisle door closed)", "files": "closed"}}
N_BATCHES = 5            # batch means, as in Stage 4
R_AIR = 287.05           # gas constant of air, J/(kg K)
CP = 1005.0              # J/(kg K), as in the room model
P0 = 101325.0


def read_log(path):
    """Read one log: returns (list of times, {sensor name: list of readings})."""
    times, values = [], {}
    for line in path.read_text().splitlines():
        line = line.strip()
        if not line.startswith("{"):          # the first line is a title
            continue
        entry = ast.literal_eval(line)        # safe: only reads Python literals
        (t, readings), = entry.items()
        times.append(t)
        for item in readings:
            (name, x), = item.items()
            values.setdefault(name, []).append(float(x))
    return times, values


def batch_se(x, n_batches=N_BATCHES):
    """Standard error of the mean from n_batches consecutive batch means."""
    x = np.asarray(x)
    m = len(x) // n_batches
    means = [x[b * m:(b + 1) * m].mean() for b in range(n_batches)]
    return float(np.std(means, ddof=1) / math.sqrt(n_batches))


def slot_height(n):
    """Middle height (z', m above the low floor) of rack slot n in their geometry."""
    rr = GEOM["rack_row"]
    return rr["slot1_bottom_z"] + (n - 0.5) * rr["u_height"]


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    result = {"designs": {}}
    rows = []
    for key, d in DESIGNS.items():
        times, vals = read_log(RAW / f"netbotz_sensor_values_door_{d['files']}_temperature.txt")
        sensors = {}
        for name, x in vals.items():
            m = re.search(r"(\d+)U", name)
            if m is None:                      # 'Temperature (1)' is an unused channel (always 0)
                continue
            n = int(m.group(1))
            x = np.array(x)
            sensors[n] = {"mean_C": float(x.mean()), "sd_C": float(x.std(ddof=1)),
                          "se_C": batch_se(x), "min_C": float(x.min()), "max_C": float(x.max()),
                          "n_readings": int(len(x)), "z_model_m": slot_height(n)}
        ct, cv = read_log(RAW / f"inrow_cooler_sensor_door_{d['files']}.txt")
        mean = {k: float(np.mean(v)) for k, v in cv.items()}
        t_sup = mean["airIRG2RDT2StatusSupplyAirTempMetric[C]"]
        t_ret = mean["airIRG2RDT2StatusReturnAirTempMetric[C]"]
        # The air flow is logged as "8.07 L/s"; the CFD case of the same authors uses
        # 0.812 m3/s, i.e. the logged number is in units of 100 L/s. We use the CFD value.
        q_cfd = GEOM["cooler"]["flow_m3_s"]
        rho_sup = P0 / (R_AIR * (t_sup + 273.15))
        heat_air = rho_sup * q_cfd * CP * (t_ret - t_sup)
        cooler = {"supply_C": t_sup, "return_C": t_ret,
                  "supply_sd_C": float(np.std(cv["airIRG2RDT2StatusSupplyAirTempMetric[C]"], ddof=1)),
                  "return_sd_C": float(np.std(cv["airIRG2RDT2StatusReturnAirTempMetric[C]"], ddof=1)),
                  "min_rack_inlet_C": mean["airIRG2GroupStatusMinRackInletTempMetric[C]"],
                  "airflow_logged_L_s": mean["airIRG2GroupStatusAirFlowMetric[L/s]"],
                  "cooling_output_kW": mean["airIRG2GroupStatusCoolOutput[KWh]"],
                  "fan_speed_pct": mean["airIRG2RDT2StatusEvaporatorFanSpeed[%]"],
                  "heat_carried_by_air_W": heat_air, "n_readings": len(ct)}
        # Heat of the loaded servers listed in their layout file
        with open(RAW / f"layout_{'previous' if key == 'open' else 'retrofitted'}Design.csv") as f:
            layout = [r for r in csv.DictReader(f) if float(r["pwrConsumption"]) > 0]
        it_power = sum(float(r["pwrConsumption"]) for r in layout)
        result["designs"][key] = {"label": d["label"], "log_start": times[0], "log_end": times[-1],
                                  "sensors": {str(n): sensors[n] for n in sorted(sensors)},
                                  "cooler": cooler, "listed_it_power_W": it_power}
        for n in sorted(sensors):
            s = sensors[n]
            rows.append([key, n, f"{s['z_model_m']:.4f}", f"{s['mean_C']:.3f}", f"{s['sd_C']:.3f}",
                         f"{s['se_C']:.3f}", s["n_readings"]])

    # Day-to-day spread of their processed averages (retrofitted design only)
    days = {}
    with open(RAW / "exhaust_temp_retrofittedDesign_case.csv") as f:
        for r in csv.DictReader(f):
            days[int(r["Height (U)"])] = [float(r[c]) for c in ("31 May Avg-Temp", "02 June Avg-Temp",
                                                                 "03 June Avg-Temp")]
    result["day_to_day_range_C"] = {str(n): max(v) - min(v) for n, v in sorted(days.items())}
    result["day_to_day_range_max_C"] = max(result["day_to_day_range_C"].values())
    result["day_to_day_range_mean_C"] = float(np.mean(list(result["day_to_day_range_C"].values())))

    # Their processed averages for the two designs (data/Plots/.../exhaust_temp.csv)
    # against our 2-hour means of the raw logs, taking the column headers at
    # their word. (Their plotting script c2.py reads these two columns the other
    # way round: column 3 for the previous design and column 2 for the
    # retrofitted one.) Large differences are why we use the raw logs.
    plots = {}
    with open(RAW / "exhaust_temp_Plots.csv", encoding="utf-8") as f:
        for r in csv.reader(f):
            if r and r[0].strip().isdigit():
                plots[r[0].strip()] = (float(r[2]), float(r[3]))
    gap = {}
    for k, col in (("open", 0), ("closed", 1)):
        s = result["designs"][k]["sensors"]
        gap[k] = {n: plots[n][col] - s[n]["mean_C"] for n in s if n in plots}
    result["processed_minus_raw_C"] = gap
    result["processed_minus_raw_max_C"] = {k: max(abs(v) for v in g.values()) for k, g in gap.items()}

    # Measured effect of closing the door (closed minus open), sensor by sensor
    so, sc = result["designs"]["open"]["sensors"], result["designs"]["closed"]["sensors"]
    result["door_effect_measured_C"] = {n: sc[n]["mean_C"] - so[n]["mean_C"] for n in so}

    (OUT / "measurements.json").write_text(json.dumps(result, indent=2))
    with open(PROJECT_DIR / "data" / "kuzay2022" / "measured_exhaust_rack3.csv", "w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(["design", "slot_U", "z_model_m", "mean_C", "sd_C", "se_batch_C", "n_readings"])
        w.writerows(rows)
    with open(PROJECT_DIR / "data" / "kuzay2022" / "measured_cooler.csv", "w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        keys = list(result["designs"]["open"]["cooler"])
        w.writerow(["design"] + keys + ["listed_it_power_W"])
        for k, d in result["designs"].items():
            w.writerow([k] + [f"{d['cooler'][c]:.4f}" if isinstance(d["cooler"][c], float) else d["cooler"][c]
                              for c in keys] + [d["listed_it_power_W"]])

    # ---- Print a summary ------------------------------------------------------------
    print(f"{'slot':>5s} {'z (m)':>6s} {'open: mean  sd':>15s} {'closed: mean  sd':>17s} {'closed-open':>11s}"
          f" {'day-to-day':>10s}")
    for n in so:
        print(f"{n + 'U':>5s} {so[n]['z_model_m']:6.3f} {so[n]['mean_C']:9.2f} {so[n]['sd_C']:5.2f}"
              f" {sc[n]['mean_C']:11.2f} {sc[n]['sd_C']:5.2f} {result['door_effect_measured_C'][n]:+11.2f}"
              f" {result['day_to_day_range_C'].get(n, float('nan')):10.1f}")
    for k, d in result["designs"].items():
        c = d["cooler"]
        print(f"{k:6s}: cooler supply {c['supply_C']:.2f} C, return {c['return_C']:.2f} C, "
              f"air carries {c['heat_carried_by_air_W'] / 1000:.2f} kW (cooler reports "
              f"{c['cooling_output_kW']:.2f} kW); listed IT power {d['listed_it_power_W'] / 1000:.2f} kW")
    print("Their processed averages minus our raw-log means (largest): "
          + ", ".join(f"{k} {v:.2f} K" for k, v in result["processed_minus_raw_max_C"].items()))
    print(f"Wrote {OUT / 'measurements.json'}")


if __name__ == "__main__":
    main()
