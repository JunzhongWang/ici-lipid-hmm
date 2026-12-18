#!/usr/bin/env python3
"""K1 step3: genome x KO -> 样本KO丰度投影 -> KO-PC1 评分 -> 双口径 NRI/IDI + bootstrap CI.

严格复用 taxonomy 层(tax_model.py)/路线A(step3) 的评估框架, 保证三层头对头可比:
  - 投影: genome x KO --strain_taxonomy_quality(genome->sTrain)--> strain x KO
          --strain_abundances(lane x strain count)--> 样本 KO 丰度(CPM)
  - 表征: log1p(CPM) 全样本 StandardScaler + PCA(1) PC1, z-score (与 taxonomy 同法)
  - 基线 = ALB+LDH+NLR; LogisticRegression(max_iter=1000, solver=lbfgs)
  - 双口径: paper (R26/NR51) 主; §13.6 (R26/NR80) 敏感
  - nri_idi 逐字复用; 分层 bootstrap B=1000 seed=0 percentile CI; 回验 all_match
scope: secondary/exploratory, KO genetic potential, hypothesis-generating, R=26.
"""
import os, csv, json
import numpy as np
import openpyxl
from sklearn.decomposition import PCA
from sklearn.preprocessing import StandardScaler
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score

BASE = "/data/gunjur_A"
HERE_XLSX = f"{BASE}/../gunjur_A_input/gj_MOESM3_springer.xlsx"
XLSX = "/data/gunjur_A_input/gj_MOESM3_springer.xlsx"
MTABLE = "/data/gunjur_A_input/gunjur_modeling_table.tsv"
GENOME_KO = f"{BASE}/genome_ko.tsv"


def load_tsv(p):
    with open(p) as f:
        r = csv.DictReader(f, delimiter="\t")
        return list(r)


def nri_idi(y, p_base, p_new, cutoff=0.20):
    """与 step3_project_model.py / tax_model.py 逐字一致。"""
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


# 1) genome x KO 二元矩阵
with open(GENOME_KO) as f:
    hdr = f.readline().rstrip("\n").split("\t")
    kos = hdr[1:]
    gk = {}
    for line in f:
        p = line.rstrip("\n").split("\t")
        gk[p[0]] = np.array([int(x) for x in p[1:]], dtype=float)
print(f"genome x KO: {len(gk)} genomes x {len(kos)} KOs", flush=True)

# 2) genome -> strain 映射 (strain_taxonomy_quality)
wb = openpyxl.load_workbook(XLSX, read_only=True, data_only=True)
ws = wb["strain_taxonomy_quality"]
it = ws.iter_rows(values_only=True)
h = next(it)
idx = {n: i for i, n in enumerate(h)}
genome_to_strain = {}
for r in it:
    g = str(r[idx["genome"]]).replace(".fa", "")
    s = str(r[idx["sTrain"]])
    genome_to_strain[g] = s
print(f"taxonomy map: {len(genome_to_strain)} genome->strain", flush=True)

# 3) strain_abundances: lane x strain count
ws2 = wb["strain_abundances"]
rows2 = list(ws2.iter_rows(values_only=True))
h2 = rows2[0]
strain_cols = list(h2[1:])
strain_to_idx = {s: i for i, s in enumerate(strain_cols)}
abund = {r[0]: np.array([float(x or 0) for x in r[1:]], dtype=float) for r in rows2[1:]}
print(f"abundance: {len(abund)} lanes x {len(strain_cols)} strains", flush=True)

# 4) strain -> KO (同菌株多基因组取并集/max)
strain_ko = {}
match_stat = {"direct": 0, "suffix_retry": 0, "unmatched": 0}
for g, vec in gk.items():
    s = genome_to_strain.get(g)
    if s is None:
        base = g.replace(".strict", "").replace(".orig", "").replace(".permissive", "")
        s = genome_to_strain.get(base)
        match_stat["suffix_retry"] += 1
    else:
        match_stat["direct"] += 1
    if s is None:
        match_stat["unmatched"] += 1
        continue
    if s not in strain_ko:
        strain_ko[s] = np.zeros(len(kos), dtype=float)
    strain_ko[s] = np.maximum(strain_ko[s], vec)
print(f"strain_KO: {len(strain_ko)} strains; stats={dict(match_stat)}", flush=True)

# 5) 投影: 样本 KO 丰度 = Σ_strain abund * strain_carries, CPM
sample_ko = {}
for lane, avec in abund.items():
    out = np.zeros(len(kos), dtype=float)
    for s, kvec in strain_ko.items():
        if s in strain_to_idx:
            out += avec[strain_to_idx[s]] * kvec
    total = avec.sum()
    out = out / total * 1e6 if total > 0 else out
    sample_ko[lane] = out
print(f"projected: {len(sample_ko)} samples", flush=True)

# 6) KO-PC1 全样本评分 (log1p CPM -> StandardScaler -> PCA(1))
lanes = [l for l in sample_ko if l in {m["lane_id"] for m in load_tsv(MTABLE)}]
mat = np.array([np.log1p(sample_ko[l]) for l in lanes], dtype=float)
mat = np.nan_to_num(mat, nan=0.0, posinf=0.0, neginf=0.0)
z = StandardScaler().fit_transform(mat)
pca = PCA(n_components=1, random_state=0)
p1 = pca.fit_transform(z).ravel()
p1 = (p1 - p1.mean()) / (p1.std() + 1e-9)
score = {l: float(p1[j]) for j, l in enumerate(lanes)}
evr = float(pca.explained_variance_ratio_[0])
print(f"KO-PC1: n_lanes={len(lanes)} explained_var={evr:.4f}", flush=True)

# 7) recs
model = {m["lane_id"]: m for m in load_tsv(MTABLE)}
recs = []
for l in lanes:
    m = model[l]
    recs.append({"lane_id": l, "label_paper": m["label_paper"], "label_s13_6": m["label_s13_6"],
                 "ALB": float(m["ALB"]), "LDH": float(m["LDH"]), "NLR": float(m["NLR"]),
                 "score_KO": score[l]})


def fit_predict(sub, use_feature=True):
    y = np.array([1 if r["_y"] == 1 else 0 for r in sub])
    Xb = np.array([[r["ALB"], r["LDH"], r["NLR"]] for r in sub], float)
    Xb = (Xb - Xb.mean(0)) / (Xb.std(0) + 1e-9)
    m0 = LogisticRegression(max_iter=1000, solver="lbfgs").fit(Xb, y)
    p0 = m0.predict_proba(Xb)[:, 1]
    if not use_feature:
        return y, p0, p0
    X = np.column_stack([Xb, np.array([r["score_KO"] for r in sub], float)])
    X = (X - X.mean(0)) / (X.std(0) + 1e-9)
    m1 = LogisticRegression(max_iter=1000, solver="lbfgs").fit(X, y)
    p1 = m1.predict_proba(X)[:, 1]
    return y, p0, p1


COHORTS = [("paper_SD_excluded_MAIN", "label_paper"), ("s13_6_SD_into_NR_SENSITIVITY", "label_s13_6")]


def make_sub(lcol):
    return [dict(r, _y=(1 if r[lcol] == "R" else 0)) for r in recs if r[lcol] in ("R", "NR")]


# 8) 点估计
results = []
for cname, lcol in COHORTS:
    sub = make_sub(lcol)
    y, p0, p1 = fit_predict(sub)
    nri, idi, up, dn = nri_idi(y, p0, p1)
    results.append({"cohort": cname, "n": len(sub), "n_R": int(y.sum()), "n_NR": int((y == 0).sum()),
                    "auc_base": round(roc_auc_score(y, p0), 3),
                    "auc_KO": round(roc_auc_score(y, p1), 3),
                    "auc_delta": round(roc_auc_score(y, p1) - roc_auc_score(y, p0), 3),
                    "nri_KO": round(nri, 3), "idi_KO": round(idi, 4),
                    "nri_up": up, "nri_down": dn})

# 9) bootstrap CI
rng = np.random.default_rng(0)
B = 1000
ci_results = []
verify = []
for cname, lcol in COHORTS:
    sub = make_sub(lcol)
    y0, p0_, _ = fit_predict(sub, False)
    _, _, p1c = fit_predict(sub)
    nc, ic, _, _ = nri_idi(y0, p0_, p1c)
    exact = next(r["nri_KO"] for r in results if r["cohort"] == cname)
    verify.append({"cohort": cname, "boot_point": round(nc, 3), "exact_point": exact})
    R = [r for r in sub if r["_y"] == 1]
    NR = [r for r in sub if r["_y"] == 0]
    nris, idis, daucs, ok = [], [], [], 0
    for b in range(B):
        # 与 tax_model.py 修复后一致: 用索引列表抽样, 避免 numpy 数组索引 list
        rs = [R[int(i)] for i in rng.integers(0, len(R))] + [NR[int(i)] for i in rng.integers(0, len(NR))]
        try:
            y, p0, p1 = fit_predict(rs)
            if len(set(y)) < 2:
                continue
            nri, idi, _, _ = nri_idi(y, p0, p1)
            daucs.append(roc_auc_score(y, p1) - roc_auc_score(y, p0))
            nris.append(nri); idis.append(idi); ok += 1
        except Exception:
            continue
    nris = np.array(nris); idis = np.array(idis); daucs = np.array(daucs)
    ci_results.append({"cohort": cname, "n": len(sub), "B": B, "seed": 0, "stratified": True,
                       "point": {"auc_KO": next(r["auc_KO"] for r in results if r["cohort"] == cname),
                                 "nri": round(nc, 3), "idi": round(ic, 4)},
                       "ci95": {"nri": [round(float(np.percentile(nris, 2.5)), 4), round(float(np.percentile(nris, 97.5)), 4)],
                                "idi": [round(float(np.percentile(idis, 2.5)), 4), round(float(np.percentile(idis, 97.5)), 4)],
                                "auc_delta": [round(float(np.percentile(daucs, 2.5)), 4), round(float(np.percentile(daucs, 97.5)), 4)]},
                       "frac_nri_pos": round(float((nris > 0).mean()), 3),
                       "n_boot_ok": ok, "n_boot_fail": B - ok})

all_match = all(abs(v["boot_point"] - v["exact_point"]) < 1e-9 for v in verify)
meta = {
    "layer": "KO (genetic potential, genome->strain abundance projection, log1p CPM PCA PC1)",
    "n_genomes": len(gk), "n_KOs": len(kos), "n_strains_with_KO": len(strain_ko),
    "n_samples_projected": len(sample_ko), "n_modeling_records": len(recs),
    "KO_PC1_explained_var": round(evr, 4),
    "baseline": "ALB+LDH+NLR",
    "primary_label": "paper (SD excluded, R26/NR51)",
    "sensitivity_label": "§13.6 (SD into NR, R26/NR80)",
    "scope": "secondary/exploratory, KO genetic potential, hypothesis-generating, R=26",
    "nri_idi_definition": "与 HMM/taxonomy 层逐字一致: category-free by direction; IDI=mean|p_new-p_base|",
    "results": results, "verify": verify, "all_match": all_match, "bootstrap": ci_results,
}
with open(f"{BASE}/stepK1_results.json", "w") as j:
    json.dump(meta, j, indent=2, ensure_ascii=False)
print("=== RESULTS ===")
print(json.dumps(meta, indent=2, ensure_ascii=False), flush=True)
print("KO_MODEL_DONE all_match=", all_match, flush=True)
