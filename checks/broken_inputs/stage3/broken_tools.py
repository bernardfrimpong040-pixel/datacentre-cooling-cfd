"""
broken_tools.py  --  the Stage 3 analysis tools with ONE deliberate slip,
used by  python checks/check_stage3.py --demo-broken  to show check C7 catches it.

The slip: the extrapolated value uses r^p instead of (r^p - 1) in the denominator,
    phi_ext = (r^p phi_1 - phi_2) / r^p        (wrong)
    phi_ext = (r^p phi_1 - phi_2) / (r^p - 1)  (right)
Everything else is the real code from scripts/s3_02_analyse_benchmarks.py.
"""
import importlib.util
import math
from pathlib import Path

_p = Path(__file__).resolve().parents[3] / "scripts" / "s3_02_analyse_benchmarks.py"
_spec = importlib.util.spec_from_file_location("s3_02_real", _p)
_real = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(_real)

reattachment = _real.reattachment
peak_parabola = _real.peak_parabola
column_values = _real.column_values
wall_nusselt = _real.wall_nusselt


def gci(phi_fine, phi_med, phi_coarse, r):
    out = _real.gci(phi_fine, phi_med, phi_coarse, r)
    if out["p"] is not None:
        rp = r ** out["p"]
        out["phi_ext"] = (rp * phi_fine - phi_med) / rp          # <-- the slip
    return out
