"""
s7_01_journal_numbers.py  --  Stage 7, step 1: every number of the journal
manuscript, taken from the results files.

The journal manuscript (paper/journal/jep_manuscript.tex) never types a result
by hand. Every number in it is a LaTeX command such as \nPhiNineOpenHot, and
this script writes the definitions of all of them into
paper/journal/numbers.tex, reading them from the results of Stages 3-6. So
when the scripts are run again on another computer (for example the author's
laptop), running this script and recompiling puts that computer's results into
the manuscript, and check C1 of checks/check_stage7.py makes sure the file is
not out of date.

It also writes two tables of the manuscript from the same results:
  paper/journal/tab_j_validation.tex   the benchmark results (Stage 3)
  paper/journal/tab_j_design.tex       the metrics of every room case (Stages 5a, 5b)
  paper/journal/tab_j_kuzay.tex        the measured room: errors against the uncertainties (Stage 8)
and a copy of all numbers in results/stage7/journal_numbers.json.

How to run (from the project folder):
    python scripts/s7_01_journal_numbers.py
    python scripts/s7_01_journal_numbers.py --results other_folder   (read another results folder)
Run time: about one second. It needs the results of Stages 3, 4, 4b, 5a, 5b
and 6 and the machine comparison (scripts/s5b_05_compare_machines.py); if one
is missing it says which script to run and stops.
"""

import argparse
import json
import sys
from pathlib import Path

PROJECT_DIR = Path(__file__).resolve().parent.parent
JOURNAL = PROJECT_DIR / "paper" / "journal"

# Which file each stage's results live in, and the script that makes it (for the error message).
SOURCES = {
    "bench": ("stage3/benchmark_summary.json", "scripts/s3_02_analyse_benchmarks.py"),
    "room": ("stage4/room_summary.json", "scripts/s4_02_analyse_room.py"),
    "kuzay": ("stage4b/kuzay_summary.json", "scripts/s4b_04_analyse_kuzay.py"),
    "s5a": ("stage5a/design_summary.json", "scripts/s5a_03_analyse_design.py"),
    "s5b": ("stage5b/stage5b_summary.json", "scripts/s5b_03_analyse.py"),
    "sur": ("stage6/surrogate_summary.json", "scripts/s6_02_surrogate.py"),
    "uq": ("stage6/uq_summary.json", "scripts/s6_03_uncertainty.py"),
    "mach": ("machine_comparison.json", "scripts/s5b_05_compare_machines.py"),
    "kval": ("stage8/kuzay_validation.json", "scripts/s8_04_kuzay_validation.py"),
}


def load_all(results_dir):
    """Read every results file into one dictionary R, e.g. R["s5a"] is the Stage 5a summary."""
    R = {}
    for key, (rel, script) in SOURCES.items():
        path = results_dir / rel
        if not path.exists():
            sys.exit(f"Missing {path}. Run {script} first (see the README).")
        R[key] = json.loads(path.read_text())
    # the reference values of the backward-facing step (Driver and Seegmiller 1985), kept with the benchmarks
    R["driver"] = json.loads((PROJECT_DIR / "data" / "benchmarks" / "driver_seegmiller1985.json").read_text())
    return R


# ----------------------------------------------------------------------------------------------
# Small helpers that make the list of numbers below readable.
# ----------------------------------------------------------------------------------------------
def run(R, stage, name):
    """The summary of one room case, e.g. run(R, "s5a", "s5a_base")."""
    return R[stage]["runs"][name]


def met(R, stage, name, key):
    """One metric of one room case, e.g. met(R, "s5a", "s5a_base", "inlet_max_C")."""
    return run(R, stage, name)["metrics"][key]


def trc(R, stage, name, key):
    """One tracer result of one room case (recirculation, bypass, closure error)."""
    return run(R, stage, name)["tracer"][key]


def tracer_file(R, results_dir, stage, name):
    """The full tracer results of one case (they hold the closure error)."""
    folder = {"s5a": "stage5a", "s5b": "stage5b"}[stage]          # the results folder of that stage
    return json.loads((results_dir / folder / "tracer" / f"{name}.json").read_text())


def exceed(R, phi0, which="p_exceed", sd=None):
    """The probability that the hottest inlet passes 27 C at nominal airflow ratio phi0."""
    for q in R["uq"]["exceedance"]:
        if abs(q["phi0"] - phi0) < 1e-9:
            return q["p_exceed_sd"][f"{sd:.1f}"] if sd is not None else q[which]
    raise KeyError(phi0)


# ----------------------------------------------------------------------------------------------
# The numbers. Each entry: LaTeX command name (letters only), a function of the results, the
# number of decimals, and a short description (copied into the JSON file).
# ----------------------------------------------------------------------------------------------
def provenance(R):
    """Which computer made which results, read from the OpenFOAM version recorded with every run
    (v2606 = the author's laptop, v1912 = the development machine). Returns three sentences for the
    manuscript and the cover letter, so they always say truthfully where the numbers come from."""
    groups = {
        "the benchmarks": [r.get("version") for r in R["bench"]["runs"]] if isinstance(R["bench"]["runs"], list)
        else [r.get("version") for r in R["bench"]["runs"].values()],
        "the baseline and measured rooms": [r["cost"].get("version") for r in R["room"]["runs"].values()]
        + [r["cost"].get("version") for r in R["kuzay"]["runs"].values()],
        "the first design study": [r["cost"].get("version") for r in R["s5a"]["runs"].values()],
        "the second design study with the fast model": [r["cost"].get("version") for r in R["s5b"]["runs"].values()]
        + [r["cost"].get("version") for r in R["s5b"]["failure"].values()],
    }
    laptop = [g for g, vs in groups.items() if vs and all(str(v).startswith("v26") for v in vs)]
    dev = [g for g in groups if g not in laptop]
    join = lambda xs: ", ".join(xs[:-1]) + (" and " if len(xs) > 1 else "") + xs[-1]
    if not dev:
        paper = "All results in this paper are those of the laptop."
        ack = "on a Linux development machine and again by the author on his own computer"
        letter = "I ran the whole workflow again on my own computer"
    else:
        paper = (f"The results of {join(laptop)} are those of the laptop; those of {join(dev)} are still those of "
                 f"the development machine." if laptop else "All results in this paper are those of the development machine.")
        ack = (f"on a Linux development machine; the author reran {join(laptop)} on his own computer" if laptop
               else "on a Linux development machine")
        letter = (f"I reran {join(laptop)} on my own computer" if laptop else "the workflow was run on a development machine")
    return paper, ack, letter


def number_list(R, results_dir):
    s5a, s5b = "s5a", "s5b"
    open_phi = {"0.8": "s5a_phi0.8", "0.9": "s5a_phi0.9", "1.0": "s5a_phi1.0", "1.1": "s5a_base", "1.3": "s5a_phi1.3"}
    # recirculation and bypass above the least values mass conservation allows, over the open-room cases
    ex_r = [trc(R, s5a, n, "recirc_tracer_mean") - max(0.0, 1 - float(p)) for p, n in open_phi.items()]
    ex_b = [trc(R, s5a, n, "bypass_tracer") - max(0.0, 1 - 1 / float(p)) for p, n in open_phi.items()]
    # the measured room against the uncertainty of the comparison (scripts/s8_04_kuzay_validation.py)
    kv_o, kv_c = R["kval"]["states"]["open"], R["kval"]["states"]["closed"]
    # closure error of the tracer method over all steady cases of Stages 5a and 5b
    clos = [tracer_file(R, results_dir, s5a, n)["closure_rms_K"] for n in R["s5a"]["runs"]]
    clos += [tracer_file(R, results_dir, s5b, n)["closure_rms_K"] for n in R["s5b"]["runs"]]
    # the two-stream estimate (temperatures only) against the tracer, band by band, over all Stage 5a cases
    dif = []
    for n in R["s5a"]["runs"]:
        tf = tracer_file(R, results_dir, s5a, n)
        for rack in tf["recirc_tracer_bands"]:
            dif += [a - b for a, b in zip(tf["recirc_tracer_bands"][rack], tf["recirc_T_bands"][rack])]
    rt_rms, n_bands = (sum(x * x for x in dif) / len(dif)) ** 0.5, len(dif)
    fail, failc = R["s5b"]["failure"]["s5b_fail"], R["s5b"]["failure"]["s5b_fail_cac"]
    cmp5b = R["s5b"]["compare"]
    lump = R["s5b"]["lumped"]
    sob = R["uq"]["sobol"][str(2 ** 14)]
    loo = R["sur"]["leave_one_out"]
    rep = R["sur"]["reproduction"]
    me = R["uq"]["model_error"]
    heated = R["bench"]["heated"]["Ra1e5_n128"]
    cav = R["bench"]["cavity"]["Re1000_n128"]
    bfs = R["bench"]["bfs"]["realizableKE_fine"]
    kz_o, kz_c = R["kuzay"]["comparison"]["s4b_open_h5cm_realizableKE"], R["kuzay"]["comparison"]["s4b_closed_h5cm_realizableKE"]
    blank_gap = run(R, s5a, "s5a_blank")["gap_flow"]
    prov_paper, prov_ack, prov_letter = provenance(R)
    N = [
        ("nProvenance", prov_paper, None, "which computer made which results (from the OpenFOAM versions)"),
        ("nProvenanceAck", prov_ack, None, "the same, for the Acknowledgment"),
        ("nProvenanceLetter", prov_letter, None, "the same, for the cover letter"),
        # ---- validation (Stage 3)
        ("nCavRms", max(cav["rms_u"], cav["rms_v"]), 4, "lid-driven cavity Re 1000, 128^2: largest RMS velocity error vs Ghia et al."),
        ("nHeatNuErr", heated["err_Nu_pct"] if "err_Nu_pct" in heated else 100 * (heated["Nu_avg"] / heated["ref_Nu"] - 1), 2, "heated cavity Ra 1e5, 128^2: error of mean Nu (%)"),
        ("nHeatUErr", heated["err_u_max_pct"], 2, "heated cavity Ra 1e5: error of u_max (%)"),
        ("nBfsXr", bfs["x_r_over_H"], 2, "backward-facing step: reattachment length x_r/H, fine mesh"),
        ("nBfsXrRef", R["driver"]["reattachment_x_over_H"], 2, "backward-facing step: measured x_r/H"),
        ("nBfsErr", abs(bfs["error_pct"]), 1, "backward-facing step: |error| of x_r (%)"),
        # ---- baseline 3D room (Stage 4)
        # the baseline is the Stage 5a repeat (the same case as the Stage 4 3D room, and the row of Table 2)
        ("nBaseHot", met(R, s5a, "s5a_base", "inlet_max_C"), 2, "baseline 3D room: hottest time-averaged inlet band (C)"),
        ("nBaseRTI", met(R, s5a, "s5a_base", "RTI"), 1, "baseline: RTI (%)"),
        ("nBaseSHI", met(R, s5a, "s5a_base", "SHI"), 3, "baseline: SHI"),
        ("nBaseRci", met(R, s5a, "s5a_base", "RCI_HI"), 1, "baseline: RCI_HI (%)"),
        ("nStageFourRep", R["s5a"]["repeatability_vs_stage4"]["rms_K"], 2, "baseline repeat vs Stage 4 3D room: RMS over the bands (K)"),
        ("nBaseBypass", met(R, s5a, "s5a_base", "bypass_2stream"), 3, "baseline: two-stream bypass"),
        ("nBaseR", trc(R, s5a, "s5a_base", "recirc_tracer_mean"), 3, "baseline: tracer recirculation (flux-weighted mean)"),
        ("nBaseB", trc(R, s5a, "s5a_base", "bypass_tracer"), 3, "baseline: tracer bypass"),
        ("nBaseMean", met(R, s5a, "s5a_base", "inlet_mean_C"), 2, "baseline: mean inlet (C)"),
        # ---- measured room (Stage 4b, lumped racks of Stage 5b)
        ("nKzRmsOpen", kz_o["rmse_K"], 2, "measured room, 5 cm, door open: RMS error (K)"),
        ("nKzRmsClosed", kz_c["rmse_K"], 2, "measured room, 5 cm, door closed: RMS error (K)"),
        ("nKzShapeOpen", kz_o["shape_rmse_K"], 2, "door open: RMS error after removing the bias (K)"),
        ("nKzRetLo", min(-kz_o["return_error_K"], -kz_c["return_error_K"]), 1, "return temperature too low by at least (K)"),
        ("nKzRetHi", max(-kz_o["return_error_K"], -kz_c["return_error_K"]), 1, "return temperature too low by at most (K)"),
        ("nKzPeakMeas", kz_o["measured_peak_C"], 1, "measured exhaust peak, door open (C)"),
        ("nLumpOpen", lump["comparison"]["s5b_kuzay_open_lumped_h10cm"]["rmse_K"], 2, "lumped racks, 10 cm, door open: RMS error (K)"),
        ("nLumpClosed", lump["comparison"]["s5b_kuzay_closed_lumped_h10cm"]["rmse_K"], 2, "lumped racks, door closed: RMS error (K)"),
        ("nPerServerOpen", lump["per_server_comparison"]["s4b_open_h10cm_realizableKE"]["rmse_K"], 2, "per-server racks, 10 cm, door open: RMS error (K)"),
        ("nPerServerClosed", lump["per_server_comparison"]["s4b_closed_h10cm_realizableKE"]["rmse_K"], 2, "per-server racks, door closed: RMS error (K)"),
        # ---- airflow ratio (Stage 5a)
        ("nPhiEightHot", met(R, s5a, "s5a_phi0.8", "inlet_max_C"), 2, "open room phi 0.8: hottest band (C)"),
        ("nPhiNineOpenHot", met(R, s5a, "s5a_phi0.9", "inlet_max_C"), 2, "open room phi 0.9: hottest band (C)"),
        ("nPhiOneHot", met(R, s5a, "s5a_phi1.0", "inlet_max_C"), 2, "open room phi 1.0: hottest band (C)"),
        ("nPhiThirteenHot", met(R, s5a, "s5a_phi1.3", "inlet_max_C"), 2, "open room phi 1.3: hottest band (C)"),
        ("nRciNine", met(R, s5a, "s5a_phi0.9", "RCI_HI"), 1, "phi 0.9: RCI_HI (%)"),
        ("nRciEight", met(R, s5a, "s5a_phi0.8", "RCI_HI"), 1, "phi 0.8: RCI_HI (%)"),
        ("nExRLo", min(ex_r), 3, "recirculation above its least value, open room: smallest"),
        ("nExRHi", max(ex_r), 3, "recirculation above its least value, open room: largest"),
        ("nExBLo", min(ex_b), 3, "bypass above its least value, open room: smallest"),
        ("nExBHi", max(ex_b), 3, "bypass above its least value, open room: largest"),
        ("nPhiEightB", trc(R, s5a, "s5a_phi0.8", "bypass_tracer"), 3, "phi 0.8: tracer bypass"),
        ("nRtRms", rt_rms, 3, "two-stream estimate r_T vs tracer r over all Stage 5a inlet bands: RMS"),
        ("nRtBands", n_bands, 0, "number of inlet bands in that comparison"),
        ("nClosLo", min(clos), 2, "tracer closure error, all steady cases: smallest RMS (K)"),
        ("nClosHi", max(clos), 2, "tracer closure error, all steady cases: largest RMS (K)"),
        # ---- containment
        ("nCacB", trc(R, s5a, "s5a_cac", "bypass_tracer"), 3, "CAC phi 1.1: bypass"),
        ("nCacR", abs(trc(R, s5a, "s5a_cac", "recirc_tracer_mean")), 3, "CAC phi 1.1: recirculation"),
        ("nHacB", trc(R, s5a, "s5a_hac", "bypass_tracer"), 3, "HAC phi 1.1: bypass"),
        ("nCacHot", met(R, s5a, "s5a_cac", "inlet_max_C"), 2, "CAC phi 1.1: hottest band (C)"),
        ("nHacHot", met(R, s5a, "s5a_hac", "inlet_max_C"), 2, "HAC phi 1.1: hottest band (C)"),
        ("nHacR", trc(R, s5a, "s5a_hac", "recirc_tracer_mean"), 3, "HAC phi 1.1: recirculation"),
        ("nCacNineHot", met(R, s5a, "s5a_cac_phi0.9", "inlet_max_C"), 2, "CAC phi 0.9: hottest band (C)"),
        ("nHacNineHot", met(R, s5a, "s5a_hac_phi0.9", "inlet_max_C"), 2, "HAC phi 0.9: hottest band (C)"),
        ("nCacNineR", trc(R, s5a, "s5a_cac_phi0.9", "recirc_tracer_mean"), 3, "CAC phi 0.9: recirculation"),
        ("nHacNineR", trc(R, s5a, "s5a_hac_phi0.9", "recirc_tracer_mean"), 3, "HAC phi 0.9: recirculation"),
        # ---- blanking panels
        ("nBlankHot", met(R, s5a, "s5a_blank", "inlet_max_C"), 2, "missing blanking panels: hottest band (C)"),
        ("nBlankR", trc(R, s5a, "s5a_blank", "recirc_tracer_mean"), 3, "missing blanking panels: recirculation"),
        ("nBlankB", trc(R, s5a, "s5a_blank", "bypass_tracer"), 3, "missing blanking panels: bypass"),
        ("nBlankGap", sum(v["kg_s"] for v in blank_gap.values()), 2, "air through the gaps, cold to hot aisle (kg/s)"),
        ("nBlankGapT", sum(v["kg_s"] * v["T_C"] for v in blank_gap.values()) / sum(v["kg_s"] for v in blank_gap.values()), 1, "its temperature (C)"),
        # ---- hot rack
        ("nHotHot", met(R, s5a, "s5a_hotrack", "inlet_max_C"), 2, "15 kW rack: hottest band in the room (C)"),
        ("nHotRack", met(R, s5a, "s5a_hotrack", "inlet_max_rack"), None, "15 kW rack: rack with the hottest band"),
        ("nHotR", trc(R, s5a, "s5a_hotrack", "recirc_tracer_mean"), 3, "15 kW rack: recirculation"),
        ("nHotRTI", met(R, s5a, "s5a_hotrack", "RTI"), 1, "15 kW rack: RTI (%)"),
        ("nPhiNineR", trc(R, s5a, "s5a_phi0.9", "recirc_tracer_mean"), 3, "open room phi 0.9: recirculation"),
        # ---- tile jets and positions (Stage 5b)
        ("nJetHalfHot", met(R, s5b, "s5b_jet50", "inlet_max_C"), 2, "0.6 m strip: hottest band (C)"),
        ("nJetThirdHot", met(R, s5b, "s5b_jet33", "inlet_max_C"), 2, "0.4 m strip: hottest band (C)"),
        ("nJetHalfMean", met(R, s5b, "s5b_jet50", "inlet_mean_C"), 2, "0.6 m strip: mean inlet (C)"),
        ("nJetThirdMean", met(R, s5b, "s5b_jet33", "inlet_mean_C"), 2, "0.4 m strip: mean inlet (C)"),
        ("nJetThirdRci", met(R, s5b, "s5b_jet33", "RCI_HI"), 1, "0.4 m strip: RCI_HI (%)"),
        ("nJetHalfB", trc(R, s5b, "s5b_jet50", "bypass_tracer"), 3, "0.6 m strip: bypass"),
        ("nJetThirdB", trc(R, s5b, "s5b_jet33", "bypass_tracer"), 3, "0.4 m strip: bypass"),
        ("nTilesMidHot", met(R, s5b, "s5b_tiles_mid", "inlet_max_C"), 2, "tiles at racks 2-4: hottest band (C)"),
        ("nTilesHotHot", met(R, s5b, "s5b_tiles_hot", "inlet_max_C"), 2, "20 % of tiles in hot aisles: hottest band (C)"),
        ("nTilesHotB", trc(R, s5b, "s5b_tiles_hot", "bypass_tracer"), 3, "tiles in hot aisles: bypass"),
        ("nTilesHotR", trc(R, s5b, "s5b_tiles_hot", "recirc_tracer_mean"), 3, "tiles in hot aisles: recirculation"),
        ("nTilesHotRTI", met(R, s5b, "s5b_tiles_hot", "RTI"), 1, "tiles in hot aisles: RTI (%)"),
        ("nTilesHotUp", met(R, s5b, "s5b_tiles_hot", "inlet_max_C") - met(R, s5a, "s5a_base", "inlet_max_C"), 1, "tiles in hot aisles: hottest band above the baseline (K)"),
        # ---- cooling-unit failure
        ("nFailTOpen", fail["t_first_32C_s"], 0, "open room: time until a band passes 32 C (s)"),
        ("nFailTCac", failc["t_first_32C_s"], 0, "CAC: time until a band passes 32 C (s)"),
        ("nFailTTwoSevenCac", failc["t_first_27C_s"], 0, "CAC: time until a band passes 27 C (s)"),
        ("nFailMeanT", fail["t_mean_inlet_27C_s"], 0, "open room: time until the mean inlet passes 27 C (s)"),
        ("nFailEndHot", fail["end"]["inlet_max"], 1, "open room at 300 s: hottest band (C)"),
        ("nFailEndMean", fail["end"]["inlet_mean"], 1, "open room at 300 s: mean inlet (C)"),
        ("nFailEndRet", fail["end"]["T_return"], 1, "open room at 300 s: return (C)"),
        ("nFailLimMean", fail["mixed_limits"]["inlet_C"], 1, "least mean inlet allowed by mass conservation (C)"),
        ("nFailLimRet", fail["mixed_limits"]["return_C"], 1, "return set by the energy balance (C)"),
        ("nFailCacEndHot", failc["end"]["inlet_max"], 1, "CAC at 300 s: hottest band (C)"),
        ("nFailGap", max(abs(fail["mixed_limits"]["inlet_C"] - fail["end"]["inlet_mean"]),
                         abs(fail["mixed_limits"]["return_C"] - fail["end"]["T_return"])), 1,
         "open room at 300 s: largest distance of mean inlet and return from their conservation limits (K)"),
        ("nFailDelay", failc["t_first_32C_s"] - fail["t_first_32C_s"], 0, "CAC delays the first band above 32 C by (s)"),
        # ---- second turbulence model
        ("nSstRmsBase", cmp5b["s5b_sst_base"]["rms_K"], 2, "SST vs realizable, baseline: RMS change of the bands (K)"),
        ("nSstRmsNine", cmp5b["s5b_sst_phi0.9"]["rms_K"], 2, "SST vs realizable, phi 0.9 (K)"),
        ("nSstRmsCac", cmp5b["s5b_sst_cac_phi0.9"]["rms_K"], 2, "SST vs realizable, CAC phi 0.9 (K)"),
        ("nSstMax", max(cmp5b[n]["max_K"] for n in ("s5b_sst_base", "s5b_sst_phi0.9", "s5b_sst_cac_phi0.9")), 1, "largest band change (K)"),
        ("nSstDr", max(abs(cmp5b[n]["recirc_change"]) for n in ("s5b_sst_base", "s5b_sst_phi0.9", "s5b_sst_cac_phi0.9")), 3, "largest change of the recirculation"),
        ("nSstNineHot", met(R, s5b, "s5b_sst_phi0.9", "inlet_max_C"), 1, "SST, open room phi 0.9: hottest band (C)"),
        ("nSstCacHot", met(R, s5b, "s5b_sst_cac_phi0.9", "inlet_max_C"), 1, "SST, CAC phi 0.9: hottest band (C)"),
        # ---- fast model (Stage 6)
        ("nUsEval", R["sur"]["us_per_evaluation"], 0, "fast model: microseconds per evaluation"),
        ("nRepLo", min(e["rms_K"] for e in rep.values()), 2, "fast model reproduces its own cases: smallest RMS (K)"),
        ("nRepHi", max(e["rms_K"] for e in rep.values()), 2, "largest RMS (K)"),
        ("nLooNine", loo["s5a_phi0.9"]["rms_K"], 2, "leave one out, phi 0.9: RMS (K)"),
        ("nLooOne", loo["s5a_phi1.0"]["rms_K"], 2, "leave one out, phi 1.0: RMS (K)"),
        ("nLooEleven", loo["s5a_base"]["rms_K"], 2, "leave one out, phi 1.1: RMS (K)"),
        ("nLooElevenPred", loo["s5a_base"]["hottest_pred_C"], 2, "leave one out, phi 1.1: predicted hottest band (C)"),
        ("nLooElevenCfd", loo["s5a_base"]["hottest_cfd_C"], 2, "leave one out, phi 1.1: CFD hottest band (C)"),
        ("nHotFastPred", R["sur"]["hot_rack"]["same_airflow_rise_36K"]["hottest_pred_C"], 2, "15 kW rack from the baseline tables: hottest band (C)"),
        ("nHotFastCfd", R["sur"]["hot_rack"]["same_airflow_rise_36K"]["hottest_cfd_C"], 2, "15 kW rack, CFD: hottest band (C)"),
        ("nHotOwnRms", R["sur"]["hot_rack"]["own_tables"]["rms_K"], 2, "15 kW rack with its own tables: RMS (K)"),
        ("nSobPhi", sob["phi"]["S"], 2, "Sobol' first-order index of phi"),
        ("nSobTsup", sob["T_sup"]["S"], 2, "Sobol' first-order index of the supply temperature"),
        ("nSobRacks", sob["all rack powers"]["S"], 2, "Sobol' first-order index of all rack powers together"),
        ("nYsd", sob["_var"] ** 0.5, 1, "standard deviation of the hottest inlet over the input ranges (K)"),
        ("nPOne", exceed(R, 1.0), 2, "P(hottest > 27 C) at phi0 = 1.0, fast model alone"),
        ("nPNinetyFive", exceed(R, 0.95), 2, "at phi0 = 0.95, fast model alone"),
        ("nPNine", exceed(R, 0.9), 2, "at phi0 = 0.9, fast model alone"),
        ("nPOneE", exceed(R, 1.0, "p_exceed_with_model_error"), 2, "at phi0 = 1.0 with the model error"),
        ("nPOneFiveE", exceed(R, 1.05, "p_exceed_with_model_error"), 3, "at phi0 = 1.05 with the model error"),
        ("nPElevenE", exceed(R, 1.1, "p_exceed_with_model_error"), 4, "at phi0 = 1.1 with the model error"),
        ("nPOneFiveSdTwo", exceed(R, 1.05, sd=2.0), 2, "at phi0 = 1.05 with sd 2 K"),
        ("nPElevenSdTwo", exceed(R, 1.1, sd=2.0), 3, "at phi0 = 1.1 with sd 2 K"),
        ("nPElevenSdTwoPct", 100 * exceed(R, 1.1, sd=2.0), 1, "the same in per cent"),
        ("nSdTot", me["sd_K"], 2, "model-error standard deviation (K)"),
        ("nSdLoo", me["parts_K"]["fast model, leave one out"], 2, "its leave-one-out part (K)"),
        ("nSdSst", me["parts_K"]["turbulence model (SST - realizable)"], 2, "its turbulence-model part (K)"),
        ("nSdPc", me["parts_K"]["two computers"], 2, "its two-computer part (K)"),
        # ---- two computers
        ("nMachHot", R["mach"]["summary"]["inlet_max_K_max"], 2, "two computers: largest difference of the hottest band (K)"),
        ("nMachMean", R["mach"]["summary"]["inlet_mean_K_max"], 2, "two computers: largest difference of the mean inlet (K)"),
        ("nMachBands", R["mach"]["summary"]["bands_rms_K_range"][1], 2, "two computers: largest RMS difference over the bands (K)"),
        # ---- measured room: is the error larger than the uncertainty of the comparison? (scripts/s8_04)
        ("nKzUvalOpen", kv_o["rms_u_val_K"], 2, "door open: RMS of the combined uncertainty u_val over the 12 sensors (K)"),
        ("nKzUvalClosed", kv_c["rms_u_val_K"], 2, "door closed: the same (K)"),
        ("nKzMeshOpen", kv_o["rms_u_mesh_K"], 2, "door open: RMS change of the sensors between the 10 and 5 cm meshes (K)"),
        ("nKzMeshClosed", kv_c["rms_u_mesh_K"], 2, "door closed: the same (K)"),
        ("nKzMeasMax", max(kv_o["rms_u_meas_K"], kv_c["rms_u_meas_K"]), 2, "RMS measurement uncertainty (day to day), larger state (K)"),
        ("nKzHeightLo", min(kv_o["rms_u_height_K"], kv_c["rms_u_height_K"]), 1, "RMS uncertainty from the sensor heights, smaller state (K)"),
        ("nKzHeightHi", max(kv_o["rms_u_height_K"], kv_c["rms_u_height_K"]), 1, "the same, larger state (K)"),
        ("nKzInOneOpen", kv_o["within_1u"], 0, "door open: sensors with |error| <= u_val (of 12)"),
        ("nKzInOneClosed", kv_c["within_1u"], 0, "door closed: the same (of 12)"),
        ("nKzInTwoOpen", kv_o["within_2u"], 0, "door open: sensors with |error| <= 2 u_val (of 12)"),
        ("nKzInTwoClosed", kv_c["within_2u"], 0, "door closed: the same (of 12)"),
        ("nKzBelowLo", min(-kv_o["parts"]["below"]["bias_K"], -kv_c["parts"]["below"]["bias_K"]), 1, "below the servers (20-24U): model too cold by at least (K)"),
        ("nKzBelowHi", max(-kv_o["parts"]["below"]["bias_K"], -kv_c["parts"]["below"]["bias_K"]), 1, "the same, at most (K)"),
        ("nKzPeakErrLo", min(kz_row(kv_o, 28)["error_K"], kz_row(kv_c, 28)["error_K"]), 1, "28U (behind the 308 W server): model too warm by at least (K)"),
        ("nKzPeakErrHi", max(kz_row(kv_o, 28)["error_K"], kz_row(kv_c, 28)["error_K"]), 1, "the same, at most (K)"),
        ("nKzPeakUHi", max(kz_row(kv_o, 28)["u_val_K"], kz_row(kv_c, 28)["u_val_K"]), 1, "28U: combined uncertainty u_val, larger state (K)"),
        ("nKzTopErr", -kz_row(kv_o, 34)["error_K"], 1, "34U, door open: model too cold by (K)"),
        ("nKzTopU", kz_row(kv_o, 34)["u_val_K"], 1, "34U, door open: combined uncertainty u_val (K)"),
    ]
    return N


def wording_conditions(v):
    """Statements in the manuscript whose WORDS depend on the numbers. Each entry: what the text says, and
    whether the numbers (dictionary v: command name -> value) still support it. If one turns False after a
    new run, the sentence named must be reworded; check C2 of checks/check_stage7.py fails until then."""
    T = 27.0                                    # the ASHRAE recommended upper inlet temperature (C)
    return [
        ("Sec 3.3: the open room exceeds 27 C at phi <= 0.9 but not at 1.0",
         v["nPhiNineOpenHot"] > T and v["nPhiEightHot"] > T and v["nPhiOneHot"] < T),
        ("Sec 3.3: the open room never reaches the least values (excesses > 0)", v["nExRLo"] > 0 and v["nExBLo"] > 0),
        ("Sec 3.4: CAC at phi 1.1 has no recirculation and only the surplus as bypass",
         v["nCacR"] < 0.005 and abs(v["nCacB"] - (1 - 1 / 1.1)) < 0.005),
        ("Sec 3.4: both containments give the least recirculation 0.100 at phi 0.9",
         abs(v["nCacNineR"] - 0.1) < 0.005 and abs(v["nHacNineR"] - 0.1) < 0.005),
        ("Sec 3.4: with containment at phi 0.9 every band is below 27 C", v["nCacNineHot"] < T and v["nHacNineHot"] < T),
        ("Sec 3.5: the blanking gaps pass more than the surplus (0.415 kg/s), and it is near supply temperature",
         v["nBlankGap"] > 0.415 and v["nBlankGapT"] < 20.0),
        ("Sec 3.5: the hot rack acts like a lower airflow ratio (recirculation within 0.03 of phi 0.9)",
         abs(v["nHotR"] - v["nPhiNineR"]) < 0.03),
        ("Sec 3.6: faster jets make the inlets worse (mean and hottest rise with the narrower strip)",
         v["nBaseMean"] < v["nJetHalfMean"] < v["nJetThirdMean"] and v["nBaseHot"] < v["nJetHalfHot"] < v["nJetThirdHot"]),
        ("Sec 3.6: tiles in the hot aisles leave RTI within 0.5 points of the baseline",
         abs(v["nTilesHotRTI"] - v["nBaseRTI"]) < 0.5),
        ("Sec 3.7: the open room ends within about 0.5 K of both conservation limits", v["nFailGap"] <= 0.5),
        ("Sec 3.7: containment delays the first band above 32 C (by 'about a minute': 30-90 s)", 30 <= v["nFailDelay"] <= 90),
        ("Sec 3.8: with SST the open room still exceeds 27 C at phi 0.9 and CAC stays below",
         v["nSstNineHot"] > T and v["nSstCacHot"] < T),
        ("Sec 3.2: lumped racks make the comparison worse", v["nLumpOpen"] > v["nPerServerOpen"]),
        ("Sec 3.9: leave-one-out is worst at phi 1.1 and overestimates there",
         v["nLooEleven"] >= max(v["nLooNine"], v["nLooOne"]) and v["nLooElevenPred"] > v["nLooElevenCfd"]),
        ("Sec 3.9 / abstract: 10 % surplus keeps P(> 27 C) below about 2 % even with sd 2 K", v["nPElevenSdTwo"] < 0.025),
        ("Sec 3.9: P(> 27 C) is practically zero at phi0 >= 1.05 without model error",
         v["nPOneFiveE"] >= 0 and v.get("_p105", 0.0) < 0.005),
        ("Sec 3.1: baseline RCI_HI is 100 % and no band above 27 C", v["nBaseRci"] > 99.95 and v["nBaseHot"] < T),
        ("Sec 3.8: the model's error at 28U is more than twice its uncertainty (a real model error)",
         v["nKzPeakErrLo"] > 2 * v["nKzPeakUHi"]),
        ("Sec 3.8: the error at 34U lies within twice its uncertainty (sensor height can explain it)",
         v["nKzTopErr"] <= 2 * v["nKzTopU"]),
        ("Sec 3.8: the sensor heights are the largest known uncertainty",
         v["nKzHeightLo"] > max(v["nKzMeshOpen"], v["nKzMeshClosed"], v["nKzMeasMax"])),
        ("Sec 3.8: below the servers the model is too cold by no more than the return-temperature deficit",
         v["nKzBelowHi"] <= v["nKzRetHi"] + 0.05),
    ]


def kz_row(state, sensor):
    """One sensor's row of the measured-room uncertainty comparison, e.g. kz_row(kv_o, 28)."""
    return next(r for r in state["rows"] if r["sensor_U"] == sensor)


def fmt(value, digits):
    """A number as text with a fixed number of decimals (text values are kept as they are)."""
    if digits is None:
        return str(value)
    if value is None:
        sys.exit("A number of the manuscript is missing in the results (None).")
    return f"{value:.{digits}f}"


def design_table(R):
    """Metrics of every steady room case, one row each (Table 3 of the manuscript)."""
    rows = [("s5a", "s5a_phi0.8", "open, $\\phi=0.8$"), ("s5a", "s5a_phi0.9", "open, $\\phi=0.9$"),
            ("s5a", "s5a_phi1.0", "open, $\\phi=1.0$"), ("s5a", "s5a_base", "baseline, $\\phi=1.1$"),
            ("s5a", "s5a_phi1.3", "open, $\\phi=1.3$"), ("s5a", "s5a_cac", "CAC"), ("s5a", "s5a_hac", "HAC"),
            ("s5a", "s5a_cac_phi0.9", "CAC, $\\phi=0.9$"), ("s5a", "s5a_hac_phi0.9", "HAC, $\\phi=0.9$"),
            ("s5a", "s5a_blank", "no blanking panels"), ("s5a", "s5a_hotrack", "one 15~kW rack"),
            ("s5b", "s5b_jet50", "tile strip 0.6~m"), ("s5b", "s5b_jet33", "tile strip 0.4~m"),
            ("s5b", "s5b_tiles_mid", "tiles at racks 2--4"), ("s5b", "s5b_tiles_hot", "20\\% tiles in hot aisles"),
            ("s5b", "s5b_sst_base", "baseline, SST"), ("s5b", "s5b_sst_phi0.9", "open, $\\phi=0.9$, SST"),
            ("s5b", "s5b_sst_cac_phi0.9", "CAC, $\\phi=0.9$, SST")]
    out = ["\\begin{tabular*}{\\linewidth}{@{\\extracolsep{\\fill}}lrrrrrr@{}}", "\\toprule",
           "Case & $T_{\\max}$ & $\\overline{T}_{in}$ & RCI$_{\\text{HI}}$ & RTI & $\\bar r$ & $b$ \\\\",
           " & ($^\\circ$C) & ($^\\circ$C) & (\\%) & (\\%) & & \\\\", "\\midrule"]
    for stage, name, label in rows:
        m, t = run(R, stage, name)["metrics"], run(R, stage, name)["tracer"]
        z = lambda x: 0.0 if abs(x) < 5e-4 else x        # print -0.000 as 0.000
        out.append(f"{label} & {m['inlet_max_C']:.2f} & {m['inlet_mean_C']:.2f} & {m['RCI_HI']:.1f} & "
                   f"{m['RTI']:.1f} & {z(t['recirc_tracer_mean']):.3f} & {z(t['bypass_tracer']):.3f} \\\\")
    out += ["\\bottomrule", "\\end{tabular*}"]
    return "\n".join(out) + "\n"


def kuzay_table(R):
    """The measured room: error of each part of the exhaust profile against the uncertainty of the comparison."""
    st = R["kval"]["states"]
    out = ["\\begin{tabular*}{\\linewidth}{@{\\extracolsep{\\fill}}llrrrrrrrr@{}}", "\\toprule",
           " & & \\multicolumn{4}{c}{Hot-aisle door open} & \\multicolumn{4}{c}{Door closed} \\\\",
           "\\cmidrule(lr){3-6}\\cmidrule(l){7-10}",
           "Part of profile & Sensors & Bias & RMS $E$ & RMS $u_{\\text{val}}$ & $|E|\\le2u_{\\text{val}}$ "
           "& Bias & RMS $E$ & RMS $u_{\\text{val}}$ & $|E|\\le2u_{\\text{val}}$ \\\\",
           " & & (K) & (K) & (K) & & (K) & (K) & (K) & \\\\", "\\midrule"]
    labels = {"below": "below the servers", "behind": "behind the servers", "above": "above the servers"}
    for part, label in labels.items():
        o, c = st["open"]["parts"][part], st["closed"]["parts"][part]
        out.append(f"{label} & {o['slots'].replace('-', '--')} & ${o['bias_K']:+.2f}$ & {o['rms_K']:.2f} & {o['rms_u_val_K']:.2f} & "
                   f"{o['within_2u']}/{o['n']} & ${c['bias_K']:+.2f}$ & {c['rms_K']:.2f} & {c['rms_u_val_K']:.2f} & "
                   f"{c['within_2u']}/{c['n']} \\\\")
    o, c = st["open"], st["closed"]
    bias = lambda s: sum(r["error_K"] for r in s["rows"]) / len(s["rows"])
    out += ["\\midrule",
            f"all sensors & 20--42U & ${bias(o):+.2f}$ & {o['rms_error_K']:.2f} & {o['rms_u_val_K']:.2f} & "
            f"{o['within_2u']}/12 & ${bias(c):+.2f}$ & {c['rms_error_K']:.2f} & {c['rms_u_val_K']:.2f} & {c['within_2u']}/12 \\\\",
            "\\bottomrule", "\\end{tabular*}"]
    return "\n".join(out) + "\n"


def validation_table(R):
    """The three benchmarks on their finest meshes (Table 2 of the manuscript)."""
    b = R["bench"]
    cav, h5, h6, bfs = b["cavity"]["Re1000_n128"], b["heated"]["Ra1e5_n128"], b["heated"]["Ra1e6_n128"], b["bfs"]
    g = b["gci"]
    nu_err = lambda h: 100 * (h["Nu_avg"] / h["ref_Nu"] - 1)
    rows = [
        ("Lid-driven cavity, Re~1000, $128^2$", "$u$, $v$ on the centrelines (RMS, $/U$)",
         f"{cav['rms_u']:.4f}, {cav['rms_v']:.4f}", "--",
         f"{100 * g['cavity u(y=0.1719) (Re 1000)']['gci_fine']:.2f}"),
        ("Heated cavity, Ra~$10^5$, $128^2$", "$\\overline{\\mathrm{Nu}}$", f"{h5['Nu_avg']:.3f} ({h5['ref_Nu']:.3f})",
         f"{nu_err(h5):+.2f}", f"{100 * g['heated Nu (Ra 1e5)']['gci_fine']:.2f}"),
        ("Heated cavity, Ra~$10^6$, $128^2$", "$\\overline{\\mathrm{Nu}}$", f"{h6['Nu_avg']:.3f} ({h6['ref_Nu']:.3f})",
         f"{nu_err(h6):+.2f}", "--"),
        ("Backward-facing step, $k$--$\\varepsilon$ (realizable)", "$x_r/H$, coarse / medium / fine",
         f"{bfs['realizableKE_coarse']['x_r_over_H']:.2f} / {bfs['realizableKE_medium']['x_r_over_H']:.2f} / "
         f"{bfs['realizableKE_fine']['x_r_over_H']:.2f} ({R['driver']['reattachment_x_over_H']:.2f})",
         f"{bfs['realizableKE_fine']['error_pct']:+.1f}", f"{100 * g['step x_r/H (realizable k-eps)']['gci_fine']:.2f}"),
    ]
    out = ["\\begin{tabular*}{\\linewidth}{@{\\extracolsep{\\fill}}p{0.30\\linewidth}p{0.25\\linewidth}p{0.22\\linewidth}rr@{}}",
           "\\toprule", "Case & Quantity & Ours (reference) & Error (\\%) & GCI (\\%) \\\\", "\\midrule"]
    out += [" & ".join(r) + " \\\\" for r in rows]
    out += ["\\bottomrule", "\\end{tabular*}"]
    return "\n".join(out) + "\n"


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[1])
    ap.add_argument("--results", default=str(PROJECT_DIR / "results"), help="results folder to read")
    ap.add_argument("--out", default=str(JOURNAL), help="folder to write numbers.tex and the tables to")
    args = ap.parse_args()
    results_dir, out_dir = Path(args.results), Path(args.out)
    R = load_all(results_dir)
    N = number_list(R, results_dir)
    # every command name must be letters only (LaTeX rule) and appear once
    names = [n for n, _, _, _ in N]
    assert all(n.isalpha() for n in names), "LaTeX command names may contain letters only"
    assert len(names) == len(set(names)), "a command name is used twice"
    out_dir.mkdir(parents=True, exist_ok=True)
    lines = ["% numbers.tex -- written by scripts/s7_01_journal_numbers.py from the results files.",
             "% Do not edit by hand: run the script again instead.", ""]
    lines += [f"\\newcommand{{\\{n}}}{{{fmt(v, d)}}}% {desc}" for n, v, d, desc in N]
    (out_dir / "numbers.tex").write_text("\n".join(lines) + "\n")
    values = {n: v for n, v, _, _ in N}
    values["_p105"] = exceed(R, 1.05)
    conds = wording_conditions(values)
    for text, ok in conds:
        if not ok:
            print(f"WARNING: the numbers no longer support this wording -- reword it: {text}")
    (out_dir / "tab_j_design.tex").write_text(design_table(R))
    (out_dir / "tab_j_validation.tex").write_text(validation_table(R))
    (out_dir / "tab_j_kuzay.tex").write_text(kuzay_table(R))
    js = PROJECT_DIR / "results" / "stage7"
    js.mkdir(parents=True, exist_ok=True)
    (js / "journal_numbers.json").write_text(json.dumps(
        {"numbers": {n: {"value": v, "text": fmt(v, d), "description": desc} for n, v, d, desc in N},
         "wording_conditions": {text: bool(ok) for text, ok in conds}}, indent=1))
    print(f"Wrote {len(N)} numbers to {out_dir / 'numbers.tex'} and the three journal tables.")


if __name__ == "__main__":
    main()
