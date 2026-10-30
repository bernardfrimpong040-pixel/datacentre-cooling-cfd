"""
s1_03_metrics_worked_example.py  --  Stage 1, step 3: test the metric formulas
on small examples that are worked out BY HAND in the paper (Section 4).

Why: the same functions will later score every CFD case. If a formula has a
mistake here, every later result would be wrong. So we compute the metrics on
tiny examples whose answers we know exactly, and we compare.

What it does:
  1. Example A (six inlet temperatures): ASHRAE bands, RCI_HI and RCI_LO.
  2. Example B (three racks): RTI, SHI, RHI, recirculation and bypass fractions.
  3. Checks a result derived in the paper: in steady state, with all heat
     leaving through the cooling units, RTI = (rack airflow) / (cooling-unit
     airflow). We build a small energy-balanced example and confirm it.
  4. Draws a figure of the ASHRAE bands with Example A's temperatures.
  5. Writes a LaTeX table of the results for the paper.

Run time: about 2 seconds.

Run from the project folder:   python scripts/s1_03_metrics_worked_example.py
"""

import json
import shutil
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

PROJECT_DIR = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(PROJECT_DIR / "src"))
import dc_metrics as dcm  # noqa: E402

OUT_DIR = PROJECT_DIR / "results" / "stage1"
PAPER_FIG_DIR = PROJECT_DIR / "paper" / "figures"
PAPER_TAB_DIR = PROJECT_DIR / "paper" / "tables"

# ---------------------------------------------------------------------------
# The example data (the SAME numbers are used in the hand working in the paper)
# ---------------------------------------------------------------------------
EXAMPLE_A_INLETS = [20.0, 24.0, 28.0, 30.0, 17.0, 26.0]    # deg C, six inlets

EXAMPLE_B = {
    "t_supply": 18.0,                     # tile temperature, deg C
    "t_in":  [20.0, 22.0, 25.0],          # rack inlet temperatures, deg C
    "t_out": [32.0, 34.0, 37.0],          # rack outlet temperatures, deg C
    "m_dot": [0.4, 0.4, 0.4],             # rack mass flows, kg/s
    "t_return": 28.0,                     # air returning to the cooling unit
}

# Hand-calculated answers (see paper, Section 4) -- the script checks them
HAND = {
    "RCI_HI": (1 - 4 / 30) * 100,         # 86.667 %
    "RCI_LO": (1 - 1 / 18) * 100,         # 94.444 %
    "dT_equipment": 12.0,
    "RTI": 10 / 12 * 100,                 # 83.333 %
    "SHI": 13 / 49,                       # 0.26531
    "RHI": 36 / 49,                       # 0.73469
    "recirculation": [2 / 14, 4 / 16, 7 / 19],
    # mean exhaust = (32+34+37)/3 = 103/3;  b = (103/3 - 28)/(103/3 - 18) = 19/49
    "bypass": 19 / 49,                    # 0.38776
}


def run_examples():
    """Steps 1-3: compute everything and compare with the hand answers."""
    res = {}
    # ---- Example A -----------------------------------------------------------
    res["A_bands"] = dcm.ashrae_class(EXAMPLE_A_INLETS)
    res["RCI_HI"] = dcm.rci_hi(EXAMPLE_A_INLETS)
    res["RCI_LO"] = dcm.rci_lo(EXAMPLE_A_INLETS)

    # ---- Example B -----------------------------------------------------------
    b = EXAMPLE_B
    res["dT_equipment"] = dcm.mean_equipment_dt(b["t_in"], b["t_out"], b["m_dot"])
    res["RTI"] = dcm.rti(b["t_return"], b["t_supply"], res["dT_equipment"])
    res["SHI"], res["RHI"] = dcm.shi_rhi(b["t_in"], b["t_out"], b["m_dot"], b["t_supply"])
    res["recirculation"] = dcm.recirculation_fraction(b["t_in"], b["t_out"], b["t_supply"]).tolist()
    t_exhaust_mean = sum(b["t_out"]) / len(b["t_out"])  # equal flows -> plain mean
    res["bypass"] = dcm.bypass_fraction(b["t_return"], t_exhaust_mean, b["t_supply"])

    # ---- Step 3: RTI = m_racks / m_cooling for an energy-balanced room -------
    # Racks: 3 x 0.4 kg/s, each heating its air by 12 K.  Heat added:
    q_it = sum(m * dcm.CP_AIR * 12.0 for m in b["m_dot"])           # W
    m_racks = sum(b["m_dot"])
    m_cool = 1.2 * m_racks                     # cooling units move 20 % more air
    # Energy balance on the cooling unit: q_it = m_cool cp (T_return - T_supply)
    t_return_balanced = b["t_supply"] + q_it / (m_cool * dcm.CP_AIR)
    rti_balanced = dcm.rti(t_return_balanced, b["t_supply"], 12.0)
    res["balanced_T_return"] = t_return_balanced
    res["balanced_RTI"] = rti_balanced
    res["balanced_RTI_expected"] = m_racks / m_cool * 100
    return res


def compare_with_hand(res, tol=1e-9):
    """Return a list of (name, computed, hand, ok) rows."""
    rows = []
    for key in ["RCI_HI", "RCI_LO", "dT_equipment", "RTI", "SHI", "RHI", "bypass"]:
        rows.append((key, res[key], HAND[key], abs(res[key] - HAND[key]) < tol))
    for i, (c, h) in enumerate(zip(res["recirculation"], HAND["recirculation"])):
        rows.append((f"recirculation rack {i + 1}", c, h, abs(c - h) < tol))
    rows.append(("RTI = m_racks/m_cool", res["balanced_RTI"],
                 res["balanced_RTI_expected"],
                 abs(res["balanced_RTI"] - res["balanced_RTI_expected"]) < tol))
    return rows


def draw_bands(path):
    """Step 4: picture of the ASHRAE bands with Example A's inlets."""
    fig, ax = plt.subplots(figsize=(7.0, 2.6))
    bands = [(10, dcm.T_MIN_ALL, "#9ecae1", "below\nallowable"),
             (dcm.T_MIN_ALL, dcm.T_MIN_REC, "#c6dbef", "allowable\n(low)"),
             (dcm.T_MIN_REC, dcm.T_MAX_REC, "#c7e9c0", "recommended"),
             (dcm.T_MAX_REC, dcm.T_MAX_ALL, "#fdd0a2", "allowable\n(high)"),
             (dcm.T_MAX_ALL, 36, "#fcbba1", "above\nallowable")]
    for lo, hi, color, label in bands:
        ax.axvspan(lo, hi, color=color)
        # put the label in the middle of the VISIBLE part of the band (x from 12 to 35)
        ax.text((max(lo, 12) + min(hi, 35)) / 2, 0.82, label, ha="center", va="center", fontsize=8)
    for i, t in enumerate(EXAMPLE_A_INLETS):
        ax.plot(t, 0.35, "o", color="k")
        ax.annotate(f"{t:.0f}", (t, 0.35), xytext=(0, -14), textcoords="offset points",
                    ha="center", fontsize=8)
        # Show the "over-temperature" that RCI_HI adds up, as a red bar
        if t > dcm.T_MAX_REC:
            ax.plot([dcm.T_MAX_REC, t], [0.5 + 0.05 * i, 0.5 + 0.05 * i], color="#d62728", lw=3)
        if t < dcm.T_MIN_REC:
            ax.plot([t, dcm.T_MIN_REC], [0.5, 0.5], color="#1f77b4", lw=3)
    for t in [dcm.T_MIN_ALL, dcm.T_MIN_REC, dcm.T_MAX_REC, dcm.T_MAX_ALL]:
        ax.axvline(t, color="k", lw=0.6)
    ax.set_xlim(12, 35)
    ax.set_ylim(0, 1)
    ax.set_yticks([])
    ax.set_xlabel("Rack inlet temperature ($^\\circ$C)")
    ax.set_title("ASHRAE class A1 bands; red/blue bars = terms summed by RCI$_{HI}$ / RCI$_{LO}$",
                 fontsize=9)
    fig.tight_layout()
    fig.savefig(path, dpi=200)
    plt.close(fig)


def write_table(rows, path):
    """Step 5: LaTeX table comparing code output with hand working."""
    # How each quantity name should look in the paper (LaTeX maths)
    pretty = {"RCI_HI": "RCI$_{\\mathrm{HI}}$ (\\%)", "RCI_LO": "RCI$_{\\mathrm{LO}}$ (\\%)",
              "dT_equipment": "$\\Delta T_{\\mathrm{equip}}$ (K)", "RTI": "RTI (\\%)",
              "SHI": "SHI", "RHI": "RHI", "bypass": "Bypass fraction $b$",
              "RTI = m_racks/m_cool": "RTI $= \\dot m_{\\mathrm{racks}}/\\dot m_{\\mathrm{cool}}$ (\\%)"}
    lines = ["\\begin{tabular}{lrrc}", "\\toprule",
             "Quantity & Code & By hand & Match \\\\", "\\midrule"]
    for name, c, h, ok in rows:
        label = pretty.get(name, name)      # e.g. "recirculation rack 1" stays as is
        lines.append(f"{label} & {c:.5f} & {h:.5f} & {'yes' if ok else 'NO'} \\\\")
    lines += ["\\bottomrule", "\\end{tabular}"]
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def main():
    for folder in (OUT_DIR, PAPER_FIG_DIR, PAPER_TAB_DIR):
        folder.mkdir(parents=True, exist_ok=True)
    res = run_examples()
    rows = compare_with_hand(res)

    draw_bands(OUT_DIR / "fig_s1_ashrae_bands.png")
    shutil.copy(OUT_DIR / "fig_s1_ashrae_bands.png", PAPER_FIG_DIR / "fig_s1_ashrae_bands.png")
    write_table(rows, PAPER_TAB_DIR / "tab_s1_metrics_check.tex")
    (OUT_DIR / "metrics_worked_example.json").write_text(json.dumps(res, indent=2))

    print("Example A ASHRAE bands:", dict(zip(EXAMPLE_A_INLETS, res["A_bands"])))
    print(f"{'quantity':28s} {'code':>12s} {'by hand':>12s}  match")
    for name, c, h, ok in rows:
        print(f"{name:28s} {c:12.6f} {h:12.6f}  {'yes' if ok else 'NO'}")
    n_bad = sum(not ok for *_, ok in rows)
    print("ALL MATCH" if n_bad == 0 else f"{n_bad} MISMATCH(ES) -- do not continue")
    # A non-zero exit code tells the command window that something went wrong
    sys.exit(0 if n_bad == 0 else 1)


if __name__ == "__main__":
    main()
