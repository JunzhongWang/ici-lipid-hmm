#!/usr/bin/env python3
"""路线B step: reads-derived HMM-family 矩阵 + paper/§13.6 双口径 NRI/IDI (敏感性/正交验证).

严格对齐路线A step3 的统计口径, 只换输入来源:
- 路线A: genome×family 二元矩阵 × strain 丰度 -> 投影 CPM (genetic potential)
- 路线B: 每样本 reads DIAMOND->115HMM family read_count -> CPM (reads-level detection)
模块定义、基线(ALB/LDH/NLR)、nri_idi 函数、LogisticRegression 设定、gatekeeping 全部复用 step3.

scope: secondary/exploratory, reads-detection only, hypothesis-generating; R=26 不夸大.
与路线A一致: NRI category-free by direction (cutoff 定义未用); IDI=mean|Δp| (非经典IDI).
"""
import os, csv, json, numpy as np
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score

BASE = "/data/gunjur_B"
HERE = "/data/gunjur_B"   # 云端脚本与 manifest 同目录

def load_tsv(p):
    with open(p) as f:
        r = csv.reader(f, delimiter="\t")
        h = next(r)
        return h, [dict(zip(h, row)) for row in r]

# 1) 读 run_lane_label 映射
_, map_rows = load_tsv(f"{HERE}/run_lane_label.tsv")
run2meta = {r["run_accession"]: r for r in map_rows}
print(f"run->label map: {len(run2meta)} runs", flush=True)

# 2) 读每样本 family_count.tsv -> 样本(run) × family 的 CPM 矩阵
# family 全集 = 115 HMM (hmm_annot), 用并集; 缺失记 0.
all_fams = set()
raw = {}
_, _ = None, None
import glob
for p in sorted(glob.glob(f"{BASE}/matrix/*.family_count.tsv")):
    run = os.path.basename(p).replace(".family_count.tsv", "")
    fam2c = {}
    with open(p) as f:
        next(f)
        for line in f:
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 2:
                continue
            fam2c[parts[0]] = float(parts[1])
    all_fams |= set(fam2c)
    raw[run] = fam2c
fams = sorted(all_fams)
print(f"reads matrix: {len(raw)} samples x {len(fams)} families detected", flush=True)

# 3) CPM 化: read_count / 样本总 read_count * 1e6
sample_family = {}
for run, fam2c in raw.items():
    tot = sum(fam2c.values())
    vec = np.array([fam2c.get(f, 0.0) for f in fams], dtype=float)
    sample_family[run] = vec / tot * 1e6 if tot > 0 else vec

# 4) 模块评分 (与 step3 同规则)
fam_set = set(fams)
A_fams = [f for f in fams if f.startswith("Bai") or f.startswith("BSH") or "hsdh" in f.lower()]
B1_fams = [f for f in fams if f in ("cysC", "cysD", "BtSULT")]
B2_fams = [f for f in fams if f.lower() in ("kstd","ksha","hsa","cyp125","chod","cypc") or f.lower().startswith("hsa")]
print(f"module families: A={len(A_fams)} B1={len(B1_fams)} B2={len(B2_fams)}", flush=True)

# 5) 合并建模表: run -> 标签 + 临床; 只保留有 family 矩阵的 run
recs = []
for run, meta in run2meta.items():
    if run not in sample_family:
        continue
    sf = sample_family[run]
    rec = {"run": run, "label_paper": meta["label_paper"], "label_s13_6": meta["label_s13_6"],
           "ALB": float(meta["ALB"]), "LDH": float(meta["LDH"]), "NLR": float(meta["NLR"])}
    for name, fl in [("A", A_fams), ("B1", B1_fams), ("B2", B2_fams)]:
        if fl:
            fi = [fams.index(f) for f in fl]
            rec[f"ESLP_{name}"] = float(np.log1p(sf[fi]).mean())
        else:
            rec[f"ESLP_{name}"] = 0.0
    recs.append(rec)
print(f"modeling records: {len(recs)}", flush=True)

# 6) nri_idi —— 与 step3 逐字一致
def nri_idi(y, p_base, p_new, cutoff=0.20):
    y = np.asarray(y)
    n = len(y)
    up = down = 0
    for i in range(n):
        d = p_new[i] - p_base[i]
        if y[i] == 1:
            if d > 0: up += 1
            elif d < 0: down += 1
        else:
            if d < 0: up += 1
            elif d > 0: down += 1
    nri = (up - down) / n
    idi = np.mean(np.abs(p_new - p_base))
    return nri, idi, up, down

def run_cohort(label_col, label_name):
    sub = [r for r in recs if r[label_col] in ("R", "NR")]
    y = np.array([1 if r[label_col] == "R" else 0 for r in sub])
    X_base = np.array([[r["ALB"], r["LDH"], r["NLR"]] for r in sub])
    X_base = (X_base - X_base.mean(0)) / (X_base.std(0) + 1e-9)
    res = {"cohort": label_name, "n": len(sub), "n_R": int(y.sum()), "n_NR": int((y == 0).sum())}
    m0 = LogisticRegression(max_iter=1000).fit(X_base, y)
    p0 = m0.predict_proba(X_base)[:, 1]
    res["auc_base"] = round(roc_auc_score(y, p0), 3)
    for mod in ["A", "B1", "B2"]:
        X = np.column_stack([X_base, np.array([r[f"ESLP_{mod}"] for r in sub])])
        X = (X - X.mean(0)) / (X.std(0) + 1e-9)
        m = LogisticRegression(max_iter=1000).fit(X, y)
        p1 = m.predict_proba(X)[:, 1]
        nri, idi, up, dn = nri_idi(y, p0, p1)
        res[f"auc_{mod}"] = round(roc_auc_score(y, p1), 3)
        res[f"nri_{mod}"] = round(nri, 3)
        res[f"idi_{mod}"] = round(idi, 4)
        res[f"nri_up_{mod}"] = up
        res[f"nri_down_{mod}"] = dn
    return res

results = [run_cohort("label_paper", "paper_SD_excluded_MAIN"),
           run_cohort("label_s13_6", "s13_6_SD_into_NR_SENSITIVITY")]
meta = {
    "route": "B_reads_DIAMOND_115HMM (sensitivity/orthogonal to route A)",
    "n_samples_with_matrix": len(raw),
    "n_modeling_records": len(recs),
    "n_families_detected": len(fams),
    "module_family_counts": {"A": len(A_fams), "B1": len(B1_fams), "B2": len(B2_fams)},
    "baseline": "ALB+LDH+NLR (γGT作废)",
    "primary_label": "paper (SD排除, R26/NR51)",
    "sensitivity_label": "§13.6 (SD并入NR, R26/NR80)",
    "nri_idi_definition": "step3 同款: category-free NRI by direction (cutoff 定义但未用); IDI=mean|p_new-p_base|",
    "scope": "secondary/exploratory, reads-detection only, hypothesis-generating; R=26, 不夸大, 不等同湿实验",
    "results": results,
}
with open(f"{BASE}/stepB_results.json", "w") as j:
    json.dump(meta, j, indent=2, ensure_ascii=False)
print(json.dumps(meta, indent=2, ensure_ascii=False), flush=True)
