"""Model knee from the model's C/20 RPTs (Zhiwen comment 4): the same continuous two-segment fit as the measured
knee (tools/measured_knee.py), applied to the model C/20 RPT SoH interpolated at the measured RPT EFCs (C/20 RPTs,
plus CELL064's high-rate RPT, as for the measured knee). Also prints the C/3 version (the paper's earlier model knee)
for comparison.

Run from paper/:  python tools/model_knee_c20.py <results_dir> [data_dir]
"""
import sys

import numpy as np

sys.path.insert(0, ".")
sys.path.insert(0, "tools")
from measured_knee import hinge_knee, measured_knee  # noqa: E402
from sigr import analysis as an, data  # noqa: E402
from sigr.conditions import CONDITIONS  # noqa: E402


def model_knees(res, cond, data_dir):
    cap = data.load(cond, data_dir, "capacity_fade")
    x = cap["efc"].to_numpy(float)
    e = an.efc(res, res["rpt_thr"])
    o = np.argsort(e)
    y20 = np.interp(x, e[o], an.rpt_soh(res)[o])
    k20 = hinge_knee(x, y20, x[1], x[-2])
    ea, sa = an.efc(res, res["age_thr"]), an.ageing_soh(res)
    m = (ea >= x[0]) & (ea <= x[-1])
    k3 = hinge_knee(ea[m], sa[m], x[1], x[-2], n=4001)
    return k20, k3


if __name__ == "__main__":
    rd = sys.argv[1]
    dd = sys.argv[2] if len(sys.argv) > 2 else "refit_local/lam_routes/data_paper"
    for key, cond in CONDITIONS.items():
        try:
            res, _ = an.load(key, rd)
        except (OSError, FileNotFoundError):
            continue
        k20, k3 = model_knees(res, cond, dd)
        print(f"{cond.cell}: measured {measured_knee(cond, dd):.1f}  model C/20 {k20:.1f}  model C/3 {k3:.1f}")
