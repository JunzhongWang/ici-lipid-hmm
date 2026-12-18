#!/usr/bin/env python3
"""路线A step4: 给 step3 的 NRI/IDI/AUC 加 bootstrap 95% CI.

不改 step3 生产脚本. 严格复用 step3 的 nri_idi 函数与模型设定, 保证 CI 与点估计同源.
- 分层 bootstrap: 按 R/NR 分层有放回重采样, 保持每层样本数.
- B=1000, seed=0. 环境锁定 numpy1.26.4/scipy1.11.4/sklearn1.4.2/openpyxl3.1.2.
- 先回验: step4 全样本点估计须与 step3_results.json 一致, 否则 ABORT.
- 全程 secondary/exploratory/genetic-potential/hypothesis-generating, R=26 不夸大.
输出: /data/gunjur_A/step4_bootstrap_ci.json
"""
import os, csv, json, numpy as np
from collections import defaultdict

BASE = "/data/gunjur_A"
HERE = "/data/gunjur_A_input"
B = 1000
SEED = 0
rng = np.random.default_rng(SEED)


def load_tsv(p):
    with open(p) as f:
        r = csv.reader(f, delimiter="\t")
        h = next(r)
        return h, [dict(zip(h, row)) for row in r]


# ===== 1-6) 与 step3 完全相同的 recs 重建管线 =====
gf_h, gf_rows = load_tsv(f"{BASE}/genome_family.tsv")
fams = gf_h[1:]
gf = {r["genome"]: np.array([int(r[f]) for f in fams]) for r in gf_rows}
print(f"genome x family: {len(gf)} x {len(fams)}", flush=True)

import openpyxl
wb = openpyxl.load_workbook(f"{HERE}/gj_MOESM3_springer.xlsx", read_only=True, data_only=True)
ws = wb["strain_taxonomy_quality"]
it = ws.iter_rows(values_only=True)
h = next(it)
idx = {n: i for i, n in enumerate(h)}
genome_to_strain = {}
for r in it:
    if r[0] is None:
        continue
    genome_to_strain[str(r[idx["genome"]]).replace(".fa", "")] = str(r[idx["sTrain"]])

wb2 = openpyxl.load_workbook(f"{HERE}/gj_MOESM3_springer.xlsx", read_only=True, data_only=True)
rows2 = list(wb2["strain_abundances"].iter_rows(values_only=True))
strain_cols = list(rows2[0][1:])
abund = {r[0]: np.array([float(x or 0) for x in r[1:]], dtype=float) for r in rows2[1:]}

strain_family = {}
for g, vec in gf.items():
    s = genome_to_strain.get(g)
    if s is None:
        base_name = g.replace(".strict", "").replace(".orig", "").replace(".permissive", "")
        s = genome_to_strain.get(base_name)
    if s is None:
        continue
    if s not in strain_family:
        strain_family[s] = np.zeros(len(fams), dtype=int)
    strain_family[s] = np.maximum(strain_family[s], vec)

strain_to_idx = {s: i for i, s in enumerate(strain_cols)}
sample_family = {}
for lane, avec in abund.items():
    out = np.zeros(len(fams), dtype=float)
    for s, fvec in strain_family.items():
        if s in strain_to_idx:
            out += avec[strain_to_idx[s]] * fvec
    total = avec.sum()
    out = out / total * 1e6 if total > 0 else out
    sample_family[lane] = out

A_fams = [f for f in fams if f.startswith("Bai") or f.startswith("BSH") or "hsdh" in f.lower()]
B1_fams = [f for f in fams if f in ("cysC", "cysD", "BtSULT")]
B2_fams = [f for f in fams if f.lower() in ("kstd", "ksha", "hsa", "cyp125", "chod", "cypc") or f.lower().startswith("hsa")]

_, model_rows = load_tsv(f"{HERE}/gunjur_modeling_table.tsv")
recs = []
for m in model_rows:
    lane = m["lane_id"]
    if lane not in sample_family:
        continue
    sf = sample_family[lane]
    rec = {"lane_id": lane, "label_paper": m["label_paper"], "label_s13_6": m["label_s13_6"],
           "ALB": float(m["ALB"]), "LDH": float(m["LDH"]), "NLR": float(m["NLR"])}
    for name, fl in [("A", A_fams), ("B1", B1_fams), ("B2", B2_fams)]:
        if fl:
            fi = [fams.index(f) for f in fl]
            rec[f"ESLP_{name}"] = float(np.log1p(sf[fi]).mean())
        else:
            rec[f"ESLP_{name}"] = 0.0
    recs.append(rec)
print(f"recs rebuilt: {len(recs)}", flush=True)

# ===== step3 同款统计函数（逐字复用，保证同源）=====
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score

def nri_idi(y, p_base, p_new, cutoff=0.20):
    # 注: cutoff 在 step3 中定义但未使用（category-free NRI by direction），此处逐字复用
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
    return nri, idi


def fit_predict(sub, mod):
    y = np.array([1 if r["_lab"] == "R" else 0 for r in sub])
    X_base = np.array([[r["ALB"], r["LDH"], r["NLR"]] for r in sub])
    X_base = (X_base - X_base.mean(0)) / (X_base.std(0) + 1e-9)
    m0 = LogisticRegression(max_iter=1000, random_state=0, solver="lbfgs").fit(X_base, y)
    p0 = m0.predict_proba(X_base)[:, 1]
    auc0 = roc_auc_score(y, p0)
    if mod is None:
        return auc0, None, None, None
    X = np.column_stack([X_base, np.array([r[f"ESLP_{mod}"] for r in sub])])
    X = (X - X.mean(0)) / (X.std(0) + 1e-9)
    m1 = LogisticRegression(max_iter=1000, random_state=0, solver="lbfgs").fit(X, y)
    p1 = m1.predict_proba(X)[:, 1]
    nri, idi = nri_idi(y, p0, p1)
    return auc0, roc_auc_score(y, p1), nri, idi


def get_sub(label_col):
    sub = []
    for r in recs:
        if r[label_col] in ("R", "NR"):
            rr = dict(r)
            rr["_lab"] = r[label_col]
            sub.append(rr)
    return sub


# ===== 回验: step4 点估计 vs step3 已产出（不通过则 ABORT）=====
s3 = json.load(open(f"{BASE}/step3_results.json"))
s3_by_cohort = {r["cohort"]: r for r in s3["results"]}
verify = []
for label_col, cohort_name in [("label_paper", "paper_SD_excluded_MAIN"),
                                ("label_s13_6", "s13_6_SD_into_NR_SENSITIVITY")]:
    sub = get_sub(label_col)
    a0, _, _, _ = fit_predict(sub, None)
    ref = s3_by_cohort[cohort_name]
    ok = abs(round(a0, 3) - ref["auc_base"]) <= 0.001
    verify.append({"cohort": cohort_name, "step4_auc_base": round(a0, 3),
                   "step3_auc_base": ref["auc_base"], "match": bool(ok)})
    for mod in ["A", "B1", "B2"]:
        _, a1, nri, idi = fit_predict(sub, mod)
        m_auc = abs(round(a1, 3) - ref[f"auc_{mod}"]) <= 0.001
        m_nri = abs(round(nri, 3) - ref[f"nri_{mod}"]) <= 0.001
        m_idi = abs(round(idi, 4) - ref[f"idi_{mod}"]) <= 0.0001
        ok = ok and m_auc and m_nri and m_idi
        verify.append({"cohort": cohort_name, "module": mod,
                       "step4": {"auc": round(a1, 3), "nri": round(nri, 3), "idi": round(idi, 4)},
                       "step3": {"auc": ref[f"auc_{mod}"], "nri": ref[f"nri_{mod}"], "idi": ref[f"idi_{mod}"]},
                       "match": bool(m_auc and m_nri and m_idi)})
all_match = all(v["match"] for v in verify)
print(f"VERIFY all_match={all_match}", flush=True)
for v in verify:
    print(f"  {v}", flush=True)
if not all_match:
    print("VERIFY FAILED - ABORT (step4 重建管线与 step3 不一致, 不得采信)", flush=True)
    json.dump({"verify": verify, "all_match": False, "abort": True},
              open(f"{BASE}/step4_bootstrap_ci.json", "w"), indent=2, ensure_ascii=False)
    raise SystemExit(2)

# ===== 分层 bootstrap =====
def bootstrap_cohort(label_col, cohort_name):
    sub = get_sub(label_col)
    Rs = [r for r in sub if r["_lab"] == "R"]
    NRs = [r for r in sub if r["_lab"] == "NR"]
    nR, nNR = len(Rs), len(NRs)
    out = {"cohort": cohort_name, "n": len(sub), "n_R": nR, "n_NR": nNR,
           "B": B, "seed": SEED, "stratified": True, "modules": {}}
    a0_full, _, _, _ = fit_predict(sub, None)
    for mod in ["A", "B1", "B2"]:
        _, a1_full, nri_full, idi_full = fit_predict(sub, mod)
        boot_nri, boot_idi, boot_dauc = [], [], []
        n_fail = 0
        for b in range(B):
            bs = ([Rs[i] for i in rng.integers(0, nR, nR)] +
                  [NRs[i] for i in rng.integers(0, nNR, nNR)])
            try:
                a0, a1, nri, idi = fit_predict(bs, mod)
            except Exception:
                n_fail += 1
                continue
            boot_nri.append(nri)
            boot_idi.append(idi)
            boot_dauc.append(a1 - a0)
        def ci(arr):
            if not arr:
                return [None, None]
            q = np.percentile(np.asarray(arr), [2.5, 97.5])
            return [round(float(q[0]), 4), round(float(q[1]), 4)]
        out["modules"][mod] = {
            "point": {"auc": round(a1_full, 3), "auc_delta": round(a1_full - a0_full, 3),
                      "nri": round(nri_full, 3), "idi": round(idi_full, 4)},
            "ci95": {"nri": ci(boot_nri), "idi": ci(boot_idi), "auc_delta": ci(boot_dauc)},
            "frac_nri_pos": round(float(np.mean(np.asarray(boot_nri) > 0)), 3) if boot_nri else None,
            "frac_nri_neg": round(float(np.mean(np.asarray(boot_nri) < 0)), 3) if boot_nri else None,
            "n_boot_ok": len(boot_nri), "n_boot_fail": n_fail,
        }
        print(f"  [{cohort_name}] {mod}: nri={nri_full:+.3f} CI={ci(boot_nri)} "
              f"frac_pos={out['modules'][mod]['frac_nri_pos']} boot_ok={len(boot_nri)}", flush=True)
    return out


results = [
    bootstrap_cohort("label_paper", "paper_SD_excluded_MAIN"),
    bootstrap_cohort("label_s13_6", "s13_6_SD_into_NR_SENSITIVITY"),
]
final = {
    "verify": verify, "all_match": True,
    "nri_idi_definition": "step3 同款: category-free NRI by direction (cutoff 定义但未用); IDI=mean|p_new-p_base|",
    "scope": "secondary/exploratory, genetic-potential only, hypothesis-generating; R=26, CI 宽, 不夸大",
    "env": {"numpy": np.__version__, "sklearn": __import__("sklearn").__version__},
    "results": results,
}
json.dump(final, open(f"{BASE}/step4_bootstrap_ci.json", "w"), indent=2, ensure_ascii=False)
print("STEP4 DONE -> step4_bootstrap_ci.json", flush=True)
