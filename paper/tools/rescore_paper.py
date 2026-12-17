"""Every data-dependent number of the paper text, recomputed from the runs for a given data folder (used when C/20
RPTs were added to the bundle on 2026-12-17). Prints sections A-F; no figures.

    python -W ignore tools/rescore_paper.py [DATA] [DMA_DATA]       (from paper/)

DATA: the paper bundle (default refit_local/lam_routes/data_paper); DMA_DATA: the folder the SEI-variant scores use
(default outputs/dma_data/dma_ours, as sei_variants/figures.py).
"""
import glob
import importlib.util
import os
import sys

import numpy as np
import pandas as pd

HERE = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
os.chdir(HERE)
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, "tools"))
from measured_knee import measured_knee  # noqa: E402
from model_knee_c20 import model_knees  # noqa: E402
from sigr import ablations, analysis as an  # noqa: E402
from sigr.conditions import CONDITIONS  # noqa: E402

DATA = sys.argv[1] if len(sys.argv) > 1 else "refit_local/lam_routes/data_paper"
DMA_DATA = sys.argv[2] if len(sys.argv) > 2 else "outputs/dma_data/dma_ours"
KEYS = ["25deg_full_soc", "45deg_full_soc", "25deg_15-95_soc", "25deg_20-80_soc"]
CAL = KEYS[:3]
pd.set_option("display.width", 250)


def gap(res, cond, data=DATA):
    return float(an.rpt_gaps(res, cond, data)["gap_pp"].abs().mean())


print("== A. main scores (results/) ==")
for key in KEYS:
    cond = CONDITIONS[key]
    res, curves = an.load(key, "results")
    s = an.summary(res, curves, cond, DATA)
    vr = an.voltage_rmse(res, curves, cond, DATA)
    dr = an.dvdsoc_rmse(res, curves, cond, DATA)
    knee = measured_knee(cond, DATA)
    lam = an.lli_lam_table(res, cond, DATA)
    pre = lam[lam["efc"] < knee]
    vpre = vr[(vr["real_efc"] > 0.5) & (vr["real_efc"] < knee)]
    print(f"{cond.cell}: gap {s['mean_abs_soh_gap_pp']:.2f} pp; V {1e3 * s['mean_voltage_rmse_V']:.1f} mV; "
          f"dV/dDoD {s['mean_dvdsoc_rmse']:.3f}; knee meas {knee:.1f} model C/20 {model_knees(res, cond, DATA)[0]:.1f}; "
          f"RPTs scored V {len(vr)}")
    print("   V RMSE per RPT (mV):", ", ".join(f"RPT{int(r.rpt)}@{r.real_efc:.0f}:{1e3 * r.rmse_V:.0f}" for r in vr.itertuples()))
    print("   V RMSE between RPT1 and the knee (mV):", (1e3 * vpre["rmse_V"]).round(0).tolist())
    print("   DMA vs model per RPT (Si LAM, LLI):", "; ".join(
        f"{r.efc:.0f}: Si {r.LAM_si_real:.1f}/{r.LAM_si_model:.1f}, LLI {r.LLI_real:.1f}/{r.LLI_model:.1f}"
        for r in lam.itertuples()))
    if len(pre):
        print(f"   pre-knee: max DMA Si LAM {pre.LAM_si_real.max():.1f}; max |LLI model-DMA| "
              f"{(pre.LLI_model - pre.LLI_real).abs().max():.1f}")

print("\n== B. ablations (outputs_ablations_design) ==")
cmp = ablations.compare(DATA, "outputs_ablations_design", "results")
print(cmp[["ablation", "condition", "soh_gap_pp_full", "soh_gap_pp_ablation", "final_lam_si_ablation",
           "final_lli_ablation"]].round(2).to_string(index=False))

print("\n== C. parameter sensitivity (refit_local/runs/SENS_*): largest change of the mean |SoH gap| over the cells ==")
base = {k: gap(an.load(k, "results")[0], CONDITIONS[k]) for k in KEYS}
rows = []
for d in sorted(glob.glob("refit_local/runs/SENS_*")):
    if not os.path.isdir(d):
        continue
    name = os.path.basename(d)[5:]
    deltas = {k: gap(an.load(k, d)[0], CONDITIONS[k]) - base[k] for k in KEYS
              if os.path.exists(os.path.join(d, f"{k}_results.npz"))}
    k = max(deltas, key=lambda x: abs(deltas[x]))
    rows.append(dict(run=name, largest=round(deltas[k], 2), cell=CONDITIONS[k].cell,
                     **{CONDITIONS[c].cell: round(v, 2) for c, v in deltas.items()}))
print(pd.DataFrame(rows).to_string(index=False))

print("\n== D. silicon OCP variants (charge_branch) ==")
spec = importlib.util.spec_from_file_location("cb_figures", os.path.join(HERE, "charge_branch", "figures.py"))
cb = importlib.util.module_from_spec(spec)
spec.loader.exec_module(cb)
cb.DATA = DATA
runs = [{k: cb.load_run(f, k) for k in cb.KEYS} for f in
        ("refit_local/runs/CHG_ADOPT2", "refit_local/runs/CHG_OCPL_RPT4", "refit_local/runs/CHG_NODEF")]
meas_c = {k: cb.measured_charges(CONDITIONS[k]) for k in cb.KEYS}
_, summ = cb.score_tables(runs, meas_c)
cols = [c for c in summ.columns if not c.startswith("modes_")]
print(summ[cols].round(3).T.to_string())

print("\n== E. SEI-law variants (sei_variants/runs), mean |SoH gap| over the calibration cells / all four, mean V ==")
for variant in ("diffusion_both", "kinetic_both"):
    vals = []
    for d in sorted(glob.glob(f"sei_variants/runs/{variant}/*")):
        if not all(os.path.exists(os.path.join(d, f"{k}_results.npz")) for k in KEYS):
            continue
        g = {k: gap(an.load(k, d)[0], CONDITIONS[k], DMA_DATA) for k in KEYS}
        v = np.mean([1e3 * an.summary(*an.load(k, d), CONDITIONS[k], DMA_DATA)["mean_voltage_rmse_V"] for k in KEYS])
        vals.append((os.path.basename(d), np.nanmean([g[k] for k in CAL]), np.nanmean(list(g.values())), v))
    for n, c3, c4, v in vals:
        print(f"  {variant} {n}: cal {c3:.2f}, all {c4:.2f}, V {v:.1f}")
    if vals:
        print(f"  {variant} range: cal {min(x[1] for x in vals):.1f}-{max(x[1] for x in vals):.1f}, "
              f"all {min(x[2] for x in vals):.1f}-{max(x[2] for x in vals):.1f}")
g = {k: gap(an.load(k, "results")[0], CONDITIONS[k], DMA_DATA) for k in KEYS}
v = np.mean([1e3 * an.summary(*an.load(k, "results"), CONDITIONS[k], DMA_DATA)["mean_voltage_rmse_V"] for k in KEYS])
print(f"  paper model: cal {np.mean([g[k] for k in CAL]):.2f}, all {np.mean(list(g.values())):.2f}, V {v:.1f}")
