"""
s8_04_kuzay_validation.py  --  is the model's error in the measured room larger than the
uncertainties we know of?  (Answers the editor's point that the model is not well compared
with the measurements, Fig. 9 of the manuscript.)

The comparison (Stage 4b) gives, at each of the 12 exhaust sensors behind rack 3 of the room of
Kuzay et al. (2022), the error  E = model - measured.  An error is only meaningful if it is larger
than the uncertainty of the comparison itself. Following the validation method of the ASME V&V 20
standard, we combine at each sensor the uncertainties we can estimate,

    u_val = sqrt( u_mesh^2 + u_avg^2 + u_meas^2 + u_height^2 ),

  u_mesh    the change of the model value between the 10 cm and 5 cm meshes (the 5 cm value is used)
  u_avg     the batch-means standard error of the model's time average
  u_meas    the measurement's own spread: half the range of the dataset's averages of that sensor
            on three different days, combined with the standard error of the 2-hour mean. Sensor 38U
            has no day-to-day value; it gets the largest half-range of the other sensors.
  u_height  the sensor heights are uncertain by up to two rack units (2 x 46.45 mm = 0.093 m), so a
            sensor may read the temperature 0.093 m higher or lower: |dT/dz| x 0.093 m, with the
            slope dT/dz taken from the model's profile.

and ask at which sensors |E| is larger than u_val (and than 2 u_val). The heat missing from the
published inputs (the return temperature is 2.1-2.6 K too low) is a known bias, not an
uncertainty: it is reported separately, by comparing the mean error of each part of the profile
with it.

The profile is split into the three parts that behave differently (Supplementary Sec. on the
measured room): below the loaded servers (20-24U), behind them (26-32U), above them (34-42U).

Input : results/stage4b/kuzay_summary.json, results/stage4b/measurements.json
Output: results/stage8/kuzay_validation.json  (read by scripts/s7_01_journal_numbers.py)
        paper/figures/fig_s8_kuzay_uval.png      (error of each sensor with its +-2 u_val bar)
How to run (from the project folder):   python scripts/s8_04_kuzay_validation.py
Run time: under a second.
"""

import json
import math
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

PROJECT_DIR = Path(__file__).resolve().parent.parent
IN = PROJECT_DIR / "results" / "stage4b"
OUT = PROJECT_DIR / "results" / "stage8"
SENSORS = [20, 22, 24, 26, 28, 30, 32, 34, 36, 38, 40, 42]       # slot numbers (U) of the 12 sensors
RACK_UNIT = 0.04645                                                # m
DZ = 2 * RACK_UNIT                                                 # height uncertainty of a sensor (m)
FIG = PROJECT_DIR / "paper" / "figures"
PLATFORM = 0.26                     # m: the racks stand on a 0.26 m platform; heights are shown above it
SERVER_SLOTS = [(25, 32), (35, 36)]  # slots of the loaded servers of rack 3 (grey bands, as in Fig. 9)
PARTS = {"below": (20, 24), "behind": (26, 32), "above": (34, 42)}
STATES = {"open": ("s4b_open_h5cm_realizableKE", "5 cm - 10 cm (door open)"),
          "closed": ("s4b_closed_h5cm_realizableKE", "5 cm - 10 cm (door closed)")}


def slope(z, T):
    """dT/dz at every sensor: centred differences inside, one-sided at the two ends."""
    n = len(z)
    out = []
    for i in range(n):
        a, b = max(i - 1, 0), min(i + 1, n - 1)
        out.append((T[b] - T[a]) / (z[b] - z[a]))
    return out


def rms(values):
    return math.sqrt(sum(v * v for v in values) / len(values))


def one_state(state, S, M):
    run_name, diff_name = STATES[state]
    run = S["runs"][run_name]
    comp = S["comparison"][run_name]
    E = comp["errors_K"]                                           # model - measured, per sensor
    d_mesh = S["differences"][diff_name]["per_sensor_K"]           # 5 cm - 10 cm, per sensor
    se_model = run["profile_se_C"]
    day = M["day_to_day_range_C"]                                  # {"20": range, ...}; 38 is missing
    half_day = {u: day[str(u)] / 2 for u in SENSORS if str(u) in day}
    half_day_fill = max(half_day.values())
    sensors_meas = M["designs"][state]["sensors"]
    dTdz = slope(run["z_sensor_m"], run["profile_C"])

    rows = []
    for i, u in enumerate(SENSORS):
        u_mesh = abs(d_mesh[i])
        u_avg = se_model[i]
        u_meas = math.hypot(half_day.get(u, half_day_fill), sensors_meas[str(u)]["se_C"])
        u_height = abs(dTdz[i]) * DZ
        u_val = math.sqrt(u_mesh ** 2 + u_avg ** 2 + u_meas ** 2 + u_height ** 2)
        rows.append({"sensor_U": u, "error_K": E[i], "u_mesh_K": u_mesh, "u_avg_K": u_avg,
                     "u_meas_K": u_meas, "u_height_K": u_height, "u_val_K": u_val,
                     "day_to_day_filled": str(u) not in day,
                     "within_1u": abs(E[i]) <= u_val, "within_2u": abs(E[i]) <= 2 * u_val})

    parts = {}
    for name, (lo, hi) in PARTS.items():
        sel = [r for r in rows if lo <= r["sensor_U"] <= hi]
        parts[name] = {"slots": f"{lo}-{hi}U", "n": len(sel),
                       "bias_K": sum(r["error_K"] for r in sel) / len(sel),
                       "rms_K": rms([r["error_K"] for r in sel]),
                       "rms_u_val_K": rms([r["u_val_K"] for r in sel]),
                       "within_1u": sum(r["within_1u"] for r in sel),
                       "within_2u": sum(r["within_2u"] for r in sel)}
    outside = [r for r in rows if not r["within_2u"]]
    return {"run": run_name, "rows": rows, "parts": parts,
            "rms_error_K": rms(E), "rms_u_val_K": rms([r["u_val_K"] for r in rows]),
            "rms_u_mesh_K": rms([r["u_mesh_K"] for r in rows]),
            "rms_u_meas_K": rms([r["u_meas_K"] for r in rows]),
            "rms_u_height_K": rms([r["u_height_K"] for r in rows]),
            "within_1u": sum(r["within_1u"] for r in rows),
            "within_2u": sum(r["within_2u"] for r in rows),
            "outside_2u_sensors": [r["sensor_U"] for r in outside],
            "return_deficit_K": -comp["return_error_K"]}


def figure(states, path):
    """Error of the model at each sensor with a bar of +-2 u_val; red where the error is larger."""
    plt.rcParams.update({"font.size": 9, "axes.labelsize": 9, "axes.titlesize": 9, "legend.fontsize": 8,
                         "xtick.labelsize": 7, "ytick.labelsize": 7, "axes.spines.top": False,
                         "axes.spines.right": False})
    fig, axes = plt.subplots(1, 2, figsize=(7.2, 3.8), sharey=True)
    titles = {"open": "Hot-aisle door open", "closed": "Hot-aisle door closed"}
    for ax, (state, r) in zip(axes, states.items()):
        z_mid = lambda u: 1.201475 + (u - 20) * RACK_UNIT - PLATFORM     # middle of slot u, above the platform
        for a, b in SERVER_SLOTS:
            ax.axhspan(z_mid(a) - RACK_UNIT / 2, z_mid(b) + RACK_UNIT / 2, color="0.88", lw=0, zorder=0)
        ax.axvline(0, color="0.4", lw=0.8, zorder=1)
        for x in r["rows"]:
            z, e, u = z_mid(x["sensor_U"]), x["error_K"], x["u_val_K"]
            bad = not x["within_2u"]
            color = "tab:red" if bad else "0.15"
            ax.plot([e - 2 * u, e + 2 * u], [z, z], color=color, lw=1.0, alpha=0.55, zorder=2)
            ax.plot([e - u, e + u], [z, z], color=color, lw=2.6, solid_capstyle="butt", zorder=3)
            ax.plot(e, z, "o", ms=5, mfc=color if bad else "white", mec=color, mew=1.2, zorder=4)
            # sensor name just right of the panel, clear of the bars
            ax.text(1.01, z, f"{x['sensor_U']}U", fontsize=7, va="center", ha="left", color="0.35",
                    transform=ax.get_yaxis_transform(), clip_on=False)
        lim = max(abs(x["error_K"]) + 2 * x["u_val_K"] for s in states.values() for x in s["rows"])
        ax.set_xlim(-lim - 0.3, lim + 0.3)
        ax.set_xlabel("Model $-$ measured exhaust temperature, $E$ (K)")
        ax.set_title(f"{titles[state]}: {r['within_2u']} of 12 sensors within $2u_{{val}}$", loc="left")
    axes[0].set_ylabel("Height above the rack floor (m)")
    axes[0].plot([], [], color="0.15", lw=2.6, label="$\\pm u_{val}$")
    axes[0].plot([], [], color="0.15", lw=1.0, alpha=0.55, label="$\\pm 2u_{val}$")
    axes[0].plot([], [], "o", mfc="tab:red", mec="tab:red", label="$|E| > 2u_{val}$")
    axes[0].fill_between([], [], color="0.88", label="loaded servers")
    fig.legend(loc="lower center", ncol=4, frameon=False, bbox_to_anchor=(0.5, 0.0))
    fig.tight_layout(rect=(0, 0.07, 1, 1), w_pad=2.5)
    FIG.mkdir(parents=True, exist_ok=True)
    fig.savefig(path, dpi=400)
    plt.close(fig)


def main():
    S = json.loads((IN / "kuzay_summary.json").read_text(encoding="utf-8"))
    M = json.loads((IN / "measurements.json").read_text(encoding="utf-8"))
    out = {"method": "ASME V&V 20 style: |E| against u_val = sqrt(u_mesh^2+u_avg^2+u_meas^2+u_height^2)",
           "sensor_height_uncertainty_m": DZ,
           "states": {s: one_state(s, S, M) for s in STATES}}
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / "kuzay_validation.json").write_text(json.dumps(out, indent=2), encoding="utf-8")

    for s, r in out["states"].items():
        print(f"door {s}: RMS error {r['rms_error_K']:.2f} K, RMS u_val {r['rms_u_val_K']:.2f} K "
              f"(mesh {r['rms_u_mesh_K']:.2f}, measurement {r['rms_u_meas_K']:.2f}, height {r['rms_u_height_K']:.2f}); "
              f"|E| <= u_val at {r['within_1u']}/12 sensors, <= 2 u_val at {r['within_2u']}/12; "
              f"outside 2 u_val: {r['outside_2u_sensors']}; return {r['return_deficit_K']:.2f} K too low")
        for name, p in r["parts"].items():
            print(f"   {name:6s} {p['slots']:7s} bias {p['bias_K']:+.2f} K, RMS error {p['rms_K']:.2f} K, "
                  f"RMS u_val {p['rms_u_val_K']:.2f} K, within u_val {p['within_1u']}/{p['n']}, within 2 u_val {p['within_2u']}/{p['n']}")
        print("   sensor  E      u_mesh u_avg u_meas u_height u_val")
        for x in r["rows"]:
            print(f"   {x['sensor_U']:3d}U  {x['error_K']:+5.2f}  {x['u_mesh_K']:5.2f}  {x['u_avg_K']:5.2f}  {x['u_meas_K']:5.2f}"
                  f"  {x['u_height_K']:5.2f}   {x['u_val_K']:5.2f}{'' if x['within_2u'] else '  <-- outside 2 u_val'}")
    figure(out["states"], FIG / "fig_s8_kuzay_uval.png")
    print(f"Saved {OUT / 'kuzay_validation.json'} and {FIG / 'fig_s8_kuzay_uval.png'}")


if __name__ == "__main__":
    main()
