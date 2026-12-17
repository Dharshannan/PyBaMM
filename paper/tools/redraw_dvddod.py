"""Redraw the figures whose discharge derivative axis was labelled dV/dSoC with the label dV/dDoD (Zhiwen comment 12).
Same code paths, runs and data folders as the paper figures; only the label changes.

Run from paper/:  python -W ignore tools/redraw_dvddod.py [OUT]   (default outputs/dvddod_redraw)
"""
import os
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

HERE = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
os.chdir(HERE)
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, "sei_variants"))
from sigr import analysis as an, figures, plots, style  # noqa: E402
from sigr.conditions import CONDITIONS  # noqa: E402

DATA = "refit_local/lam_routes/data_paper"  # the paper's data (original CELL064 capacity table)
RESULTS = "results"  # = refit_local/runs/ADOPT2
OUT = sys.argv[1] if len(sys.argv) > 1 else os.path.join("outputs", "dvddod_redraw")
KEYS = ["25deg_full_soc", "45deg_full_soc", "25deg_15-95_soc", "25deg_20-80_soc"]


def save(fig, sub, name):
    p = style.save(fig, os.path.join(OUT, sub), name)
    plt.close(fig)
    print("written", p[0])


style.use()
# main Fig. 9 and the graphical abstract
save(figures.rpt_selection(DATA, RESULTS)[0], "", "rpt_selection")
save(figures.graphical_abstract(DATA, RESULTS), "", "GA_graphical_abstract")
# Supplementary: dV/dDoD of every RPT, model of the main text
for key in KEYS:
    res, curves = an.load(key, RESULTS)
    save(plots.rpt_dod(res, curves, CONDITIONS[key], DATA, "dvdsoc"), "", f"{key}_rpt_dvdsoc_dod")

# Supplementary: silicon OCP deformation variants, discharge dV/dDoD (charge keeps dV/dSoC)
import importlib.util  # noqa: E402


def load_module(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


cb = load_module("cb_figures", os.path.join(HERE, "charge_branch", "figures.py"))
cb.DATA = DATA
runs = [{k: cb.load_run(f, k) for k in cb.KEYS} for f in
        ("refit_local/runs/CHG_ADOPT2", "refit_local/runs/CHG_OCPL_RPT4", "refit_local/runs/CHG_NODEF")]
for key in cb.KEYS:
    meas_d = {key: cb.measured_discharges(CONDITIONS[key])}
    save(cb.dod_figure(runs, meas_d, key, "discharge", "dvdsoc"), "si", f"si_ocp_{key}_discharge_dvdsoc")

# Supplementary: rejected SEI variant (negligible graphite SEI), dV/dDoD at each RPT; its own DMA folder as before
sys.argv = sys.argv[:1]  # sei_variants/figures.py reads its own argv at import
sv = load_module("sv_figures", os.path.join(HERE, "sei_variants", "figures.py"))
d = os.path.join(sv.RUNS, "diffusion_both", f"D{sv.LOW_D:.1e}")
for key in KEYS:
    res, curves = an.load(key, d)
    save(plots.rpt_dod(res, curves, CONDITIONS[key], sv.DATA, "dvdsoc"), "si", f"si_low_d_{key}_rpt_dvdsoc")
