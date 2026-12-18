#!/usr/bin/env python3
"""校准曲线 + DCA 图（论文级），数值全部来自 calibration_dca_predictions.json。

只对 all_match=true 的数据绘图。代表表征与正文 Table 5 对齐：
  taxonomy genus / KO overall PC1 / HMM module A
每口径一张双面板图：左 calibration（分箱 + 理想对角线）、右 DCA（净收益 vs 阈值概率）。
主口径 paper_SD_excluded_MAIN (n=77) 与 敏感 s13_6 (n=106) 各一张。
"""
import json, os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
BASE = os.path.dirname(HERE)
JP = os.path.join(HERE, "calibration_dca_predictions.json")
FIGDIR = os.path.join(BASE, "figures")
os.makedirs(FIGDIR, exist_ok=True)

d = json.load(open(JP))
assert d["all_match"] is True, "all_match gate failed; refuse to plot"

REPS = [
    ("taxonomy_G_genus", "Taxonomy (genus)", "#1f77b4"),
    ("KO_overall_PC1", "KO (overall PC1)", "#ff7f0e"),
    ("HMM_A", "HMM (module A)", "#2ca02c"),
]
BASE_LABEL = "Clinical baseline (ALB/LDH/NLR)"
BASE_COLOR = "#7f7f7f"

COHORTS = [
    ("paper_SD_excluded_MAIN", "Primary (SD excluded, n=77)", "fig4_calib_dca_primary.png"),
    ("s13_6_SD_into_NR_SENSITIVITY", "Sensitivity (SD into NR, n=106)", "fig5_calib_dca_sensitivity.png"),
]

def calibration_curve_data(y, p, n_bins=5):
    """quantile 分箱，返回 (mean_pred, obs_frac, count) per non-empty bin。"""
    y = np.asarray(y, float); p = np.asarray(p, float)
    edges = np.unique(np.quantile(p, np.linspace(0, 1, n_bins + 1)))
    mp, of, cs = [], [], []
    for i in range(len(edges) - 1):
        lo, hi = edges[i], edges[i + 1]
        mask = (p >= lo) & (p <= hi if i == len(edges) - 2 else p < hi)
        if mask.sum() == 0:
            continue
        mp.append(p[mask].mean()); of.append(y[mask].mean()); cs.append(int(mask.sum()))
    return np.array(mp), np.array(of), np.array(cs)

def dca_curve(y, p, thresholds):
    """Net benefit = TP/n - (FP/n)*t/(1-t)。"""
    y = np.asarray(y, int); p = np.asarray(p, float); n = len(y)
    nb = []
    for t in thresholds:
        pred = p >= t
        tp = int(((pred) & (y == 1)).sum())
        fp = int(((pred) & (y == 0)).sum())
        nb.append(tp / n - (fp / n) * (t / (1 - t)))
    return np.array(nb)

for cname, ctitle, fname in COHORTS:
    ce = d["cohorts"][cname]
    base_feat = ce["features"]["taxonomy_G_genus"]  # p0 identical across features (same baseline)
    y = np.array(base_feat["y"], int)
    p0 = np.array(base_feat["p0"], float)
    prev = y.mean()
    n = len(y)

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12, 5.2))

    # ---- Left: calibration ----
    ax1.plot([0, 1], [0, 1], "k--", lw=1.2, alpha=0.7, label="Perfect calibration")
    mp, of, cs = calibration_curve_data(y, p0, n_bins=5)
    ax1.plot(mp, of, "o-", color=BASE_COLOR, lw=1.8, ms=6,
             label=f"{BASE_LABEL} (n={n})")
    for key, label, color in REPS:
        p1 = np.array(ce["features"][key]["p1"], float)
        mp, of, cs = calibration_curve_data(y, p1, n_bins=5)
        ax1.plot(mp, of, "s--", color=color, lw=1.5, ms=5, alpha=0.9, label=label)
    ax1.set_xlabel("Predicted probability")
    ax1.set_ylabel("Observed fraction of responders")
    ax1.set_title(f"Calibration — {ctitle}")
    ax1.set_xlim(-0.02, 1.02); ax1.set_ylim(-0.05, 1.05)
    ax1.grid(alpha=0.25)
    ax1.legend(fontsize=7.6, loc="upper left")

    # ---- Right: DCA ----
    ts = np.linspace(0.01, 0.60, 100)
    nb_none = np.zeros_like(ts)
    nb_all = prev - (1 - prev) * ts / (1 - ts)
    ax2.plot(ts, nb_all, ":", color="black", lw=1.4, label="Treat all")
    ax2.plot(ts, nb_none, "-", color="black", lw=1.2, label="Treat none")
    ax2.plot(ts, dca_curve(y, p0, ts), "-", color=BASE_COLOR, lw=2.0, label=BASE_LABEL)
    for key, label, color in REPS:
        p1 = np.array(ce["features"][key]["p1"], float)
        ax2.plot(ts, dca_curve(y, p1, ts), "--", color=color, lw=1.6, label=label)
    ax2.axhline(0, color="grey", lw=0.6, alpha=0.5)
    ax2.set_xlabel("Threshold probability")
    ax2.set_ylabel("Net benefit")
    ax2.set_title(f"Decision curve — {ctitle}")
    ax2.set_xlim(0, 0.60)
    ax2.set_ylim(-0.30, max(0.35, prev + 0.10))
    ax2.grid(alpha=0.25)
    ax2.legend(fontsize=7.6, loc="upper right")

    fig.suptitle(f"Calibration and decision-curve analysis — {ctitle}", fontsize=11.5, y=0.99)
    fig.tight_layout(rect=[0, 0, 1, 0.96])
    out = os.path.join(FIGDIR, fname)
    fig.savefig(out, dpi=200, bbox_inches="tight")
    plt.close(fig)
    print("WROTE", out, os.path.getsize(out), "bytes", flush=True)

# 记录来源与校验状态
prov = {
    "source_json": "p1_probe/calibration_dca_predictions.json",
    "data_code_sha256": d["meta"]["code_sha256"],
    "all_match": d["all_match"],
    "representative_features": {k: lab for k, lab, c in REPS},
    "net_benefit_definition": "NB(t)=TP/n - (FP/n)*t/(1-t); treat-all=prev-(1-prev)*t/(1-t); treat-none=0",
    "calibration": "quantile bins (5), observed fraction vs mean predicted; ideal diagonal",
    "cohorts": {c: {"n": d["cohorts"][c]["features"]["taxonomy_G_genus"]["n"],
                    "prevalence": round(float(np.mean(d["cohorts"][c]["features"]["taxonomy_G_genus"]["y"])), 3)}
                for c, _, _ in COHORTS},
    "generated": "2026-12-18",
}
with open(os.path.join(FIGDIR, "figures_calib_dca_sources.json"), "w") as f:
    json.dump(prov, f, indent=2, ensure_ascii=False)
print("SOURCES WRITTEN", flush=True)
