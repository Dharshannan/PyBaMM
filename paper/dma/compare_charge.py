"""Degradation modes from the C/20 discharge (our pyprobe-dma DMA, as in the paper) against the collaborators' eSOH
fits with the method of Wan et al. (Joule 2026): constant-current C/20 charge (the Joule-paper estimates) and the same
C/20 discharges. Zhiwen Wan's comment 2 on Draft v0.3.

    python dma/compare_charge.py <charge_discharge_esoh_combined_4cells.csv> [DATA] [OUT]      (from paper/)

DATA: the paper's data folder (default refit_local/lam_routes/data_paper); OUT: default outputs/dma_charge_compare.
Writes dma_charge_vs_discharge.{png,pdf} and dma_charge_vs_discharge.csv (mean / max absolute differences).
Only voltage-fit quantities are read from the collaborators' file (no expansion column).
"""
import os
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402

HERE = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
sys.path.insert(0, HERE)
from sigr import style  # noqa: E402

COLLAB = sys.argv[1]
DATA = sys.argv[2] if len(sys.argv) > 2 else os.path.join(HERE, "refit_local", "lam_routes", "data_paper")
OUT = sys.argv[3] if len(sys.argv) > 3 else os.path.join(HERE, "outputs", "dma_charge_compare")
FOLDERS = {"CELL064": "CELL064_25C_full", "CELL017": "CELL017_45C", "CELL009": "CELL009_25C_15-95",
           "CELL026": "CELL026_25C_20-80"}
TAG = {"CELL064": "CELL064, full", "CELL017": "CELL017, 45 °C", "CELL009": "CELL009, 15–95%",
       "CELL026": "CELL026, 20–80%"}
MODES = (("LAM_Si", "LAM, Si [%]"), ("LAM_Gr", "LAM, graphite [%]"), ("LAM_PE", "LAM, positive [%]"), ("LLI", "LLI [%]"))
OURS = dict(marker="o", ls="-", color="tab:orange", ms=3.6, lw=1.1)
DIS = dict(marker="^", ls=":", color="tab:red", ms=4.0, lw=1.0, mfc="white", mew=1.0)
CHG = dict(marker="v", ls="--", color="tab:green", ms=4.0, lw=1.0)
LABELS = {"ours": "DMA of the main text (C/20 discharge)",
          "discharge": "eSOH fit, C/20 discharge",
          "charge": "eSOH fit, C/20 charge"}


def ours(cell):
    f = os.path.join(DATA, FOLDERS[cell])
    lam = pd.read_csv(os.path.join(f, f"{cell}_LAM_derived.csv"))
    lli = pd.read_csv(os.path.join(f, f"{cell}_LLI.csv"))
    ref = lam[(lam["LAM_NE_silicon_pct"] == 0) & (lam["LAM_PE_pct"] == 0)].iloc[0]  # RPT1 = the reference row
    e0 = float(ref["efc"])
    d = pd.DataFrame({"rpt": lam["rpt"], "efc": lam["efc"] - e0, "LAM_Si": lam["LAM_NE_silicon_pct"],
                      "LAM_Gr": lam["LAM_NE_graphite_pct"], "LAM_PE": lam["LAM_PE_pct"]})
    li = lli.set_index("rpt")
    l0 = float(li.loc[int(ref["rpt"]), "charge_LLI"])
    d["LLI"] = [100 * float(li.loc[r, "charge_LLI_loss"]) / l0 for r in d["rpt"]]
    return d[d["efc"] >= -0.5].reset_index(drop=True), int(ref["rpt"]), e0


def collab(table, cell, direction, ref_rpt, e0):
    t = table[(table["cell"] == cell) & (table["direction"] == direction)].sort_values("rpt")
    r = t[t["rpt"] == ref_rpt].iloc[0]
    d = pd.DataFrame({"rpt": t["rpt"], "efc": t["EFC"] - e0})
    for col, name in (("Cn_Si_Ah", "LAM_Si"), ("Cn_Gr_Ah", "LAM_Gr"), ("Cp_Ah", "LAM_PE"),
                      ("lithium_inventory_Ah", "LLI")):
        d[name] = 100 * (1 - t[col].to_numpy() / r[col])
    return d[d["efc"] >= -0.5].reset_index(drop=True)


def main():
    table = pd.read_csv(COLLAB)
    table = table[[c for c in table.columns if "expansion" not in c]]
    style.use()
    fig, axs = plt.subplots(4, 4, figsize=(style.DOUBLE_IN, 7.4), sharex="row", layout="constrained")
    rows = []
    for i, cell in enumerate(FOLDERS):
        o, ref_rpt, e0 = ours(cell)
        series = {"ours": (o, OURS), "discharge": (collab(table, cell, "discharge", ref_rpt, e0), DIS),
                  "charge": (collab(table, cell, "charge", ref_rpt, e0), CHG)}
        for j, (col, lab) in enumerate(MODES):
            ax = axs[i, j]
            for name in ("charge", "discharge", "ours"):
                d, sty = series[name]
                ax.plot(d["efc"], d[col], **sty)
            style.panel_label(ax, 4 * i + j, TAG[cell] if j == 3 else None)
            ax.set_ylabel(lab)
            if i == 3:
                ax.set_xlabel("EFC since RPT1 [-]")
            for name in ("charge", "discharge"):  # differences against ours at the common RPTs
                d = series[name][0]
                m = o.merge(d, on="rpt", suffixes=("", "_c"))
                m = m[m["rpt"] > ref_rpt]
                if len(m):
                    diff = (m[col + "_c"] - m[col]).abs()
                    rows.append(dict(cell=cell, mode=col, compared=name, n=len(m), mean_abs_pp=diff.mean(),
                                     max_abs_pp=diff.max(), last_rpt=int(m["rpt"].iloc[-1]),
                                     ours_last=m[col].iloc[-1], other_last=m[col + "_c"].iloc[-1]))
    fig.legend(handles=[Line2D([], [], label=LABELS[k], **s) for k, s in (("ours", OURS), ("discharge", DIS),
                                                                           ("charge", CHG))],
               loc="outside lower center", ncol=2, fontsize=7, frameon=False)
    os.makedirs(OUT, exist_ok=True)
    print(style.save(fig, OUT, "dma_charge_vs_discharge"))
    df = pd.DataFrame(rows)
    df.to_csv(os.path.join(OUT, "dma_charge_vs_discharge.csv"), index=False)
    pd.set_option("display.width", 200)
    print(df.round(1).to_string(index=False))
    print(df.groupby(["compared", "mode"])[["mean_abs_pp", "max_abs_pp"]].agg({"mean_abs_pp": "mean",
                                                                              "max_abs_pp": "max"}).round(1))


if __name__ == "__main__":
    main()
