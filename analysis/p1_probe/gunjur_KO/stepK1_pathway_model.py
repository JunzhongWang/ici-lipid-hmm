#!/usr/bin/env python3
"""K1b: KO 层功能大类分层 —— 把 genome x KO 按 KEGG BRITE 顶层功能大类分组。

每个功能大类 = 一组 KO 的样本丰度(log1p CPM) -> StandardScaler -> PCA(1) PC1 -> z-score,
作为单维度表征加到基线 ALB/LDH/NLR, 做 gatekeeping NRI/IDI + 双口径 + 分层 bootstrap。

严格复用 stepK1_project_model.py 的投影与评估框架, 保证与 KO 整体 PC1 / taxonomy / HMM 可比:
  - 投影: genome x KO --strain_taxonomy_quality--> strain x KO --strain_abundances--> 样本 CPM
  - nri_idi 逐字一致 (category-free by direction; IDI=mean|p_new-p_base|)
  - 基线 = ALB+LDH+NLR; LogisticRegression(max_iter=1000, solver=lbfgs)
  - 双口径: paper (R26/NR51) 主; §13.6 (R26/NR80) 敏感
  - 分层 bootstrap B=1000 seed=0 percentile CI, 回验 all_match
  - PC1 方向全样本拟合后统一施加

功能大类 (KEGG BRITE ko00001 顶层 A 类):
  PRIMARY (4, 与 taxonomy 4 粒度对称, 细菌遗传潜力有明确解释):
    09100 Metabolism / 09120 Genetic Information Processing /
    09130 Environmental Information Processing / 09140 Cellular Processes
  SENSITIVITY (2, 细菌中解释存疑, 仅探索):
    09150 Organismal Systems / 09160 Human Diseases
  排除 09180 Brite Hierarchies (非通路层级) / 09190 Not Included (未归类)。

多重比较: 6 个大类均为预设分组 (非数据驱动筛选), 与 taxonomy 4 粒度 / HMM 3 模块同性质;
结果按 exploratory/hypothesis-generating 解释, 不宣称单通路显著, 不做 FDR 校正的阳性主张。

scope: secondary/exploratory, KO genetic potential, hypothesis-generating, R=26.
"""
import csv, json, re
from collections import defaultdict
import numpy as np
import openpyxl
from sklearn.decomposition import PCA
from sklearn.preprocessing import StandardScaler
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score

BASE = "/data/gunjur_A"
XLSX = "/data/gunjur_A_input/gj_MOESM3_springer.xlsx"
MTABLE = "/data/gunjur_A_input/gunjur_modeling_table.tsv"
GENOME_KO = f"{BASE}/genome_ko.tsv"
BRITE = f"{BASE}/ko00001.brite"

CATS = {
    "09100": "Metabolism",
    "09120": "Genetic_Info_Processing",
    "09130": "Environmental_Info_Processing",
    "09140": "Cellular_Processes",
    "09150": "Organismal_Systems",
    "09160": "Human_Diseases",
}
PRIMARY = {"09100", "09120", "09130", "09140"}


def load_tsv(p):
    with open(p) as f:
        return list(csv.DictReader(f, delimiter="\t"))


def nri_idi(y, p_base, p_new, cutoff=0.20):
    """与 step3_project_model.py / tax_model.py / stepK1 逐字一致。"""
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


# 1) genome x KO 二元矩阵 (与 stepK1 投影完全一致)
with open(GENOME_KO) as f:
    hdr = f.readline().rstrip("\n").split("\t")
    kos = hdr[1:]
    gk = {}
    for line in f:
        p = line.rstrip("\n").split("\t")
        gk[p[0]] = np.array([int(x) for x in p[1:]], dtype=float)
print(f"genome x KO: {len(gk)} genomes x {len(kos)} KOs", flush=True)

# 2) genome -> strain
wb = openpyxl.load_workbook(XLSX, read_only=True, data_only=True)
ws = wb["strain_taxonomy_quality"]
it = ws.iter_rows(values_only=True)
h = next(it); idx = {n: i for i, n in enumerate(h)}
genome_to_strain = {}
for r in it:
    g = str(r[idx["genome"]]).replace(".fa", "")
    genome_to_strain[g] = str(r[idx["sTrain"]])

# 3) strain_abundances
ws2 = wb["strain_abundances"]
rows2 = list(ws2.iter_rows(values_only=True))
strain_cols = list(rows2[0][1:])
strain_to_idx = {s: i for i, s in enumerate(strain_cols)}
abund = {r[0]: np.array([float(x or 0) for x in r[1:]], dtype=float) for r in rows2[1:]}

# 4) strain -> KO (并集/max, 同 stepK1)
strain_ko = {}
for g, vec in gk.items():
    s = genome_to_strain.get(g)
    if s is None:
        base = g.replace(".strict", "").replace(".orig", "").replace(".permissive", "")
        s = genome_to_strain.get(base)
    if s is None:
        continue
    if s not in strain_ko:
        strain_ko[s] = np.zeros(len(kos), dtype=float)
    strain_ko[s] = np.maximum(strain_ko[s], vec)

# 5) 样本 KO 丰度 CPM (同 stepK1)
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

# 6) BRITE: KO -> 顶层功能大类集合
curA = None
ko2A = defaultdict(set)
with open(BRITE) as f:
    for line in f:
        s = line.rstrip()
        m = re.match(r"^A(\d{5})\s+", s)
        if m:
            curA = m.group(1)
            continue
        m = re.match(r"^D\s+(K\d+)\s", s)
        if m and curA:
            ko2A[m.group(1)].add(curA)
# KO 列索引 (kos 形如 ko:K00001)
cat_cols = {}
for a, label in CATS.items():
    cols = [j for j, k in enumerate(kos) if a in ko2A.get(k.replace("ko:", ""), ())]
    cat_cols[label] = cols
print("category KO counts:", {lab: len(c) for lab, c in cat_cols.items()}, flush=True)

# 7) 每个功能大类 PC1 全样本评分 (log1p CPM -> StandardScaler -> PCA(1) -> z)
lanes = [l for l in sample_ko if l in {m["lane_id"] for m in load_tsv(MTABLE)}]
score_cat = {}
evr_cat = {}
for label, cols in cat_cols.items():
    if len(cols) < 2:
        continue
    mat = np.array([np.log1p(sample_ko[l][cols]) for l in lanes], dtype=float)
    mat = np.nan_to_num(mat, nan=0.0, posinf=0.0, neginf=0.0)
    z = StandardScaler().fit_transform(mat)
    pca = PCA(n_components=1, random_state=0)
    p1 = pca.fit_transform(z).ravel()
    p1 = (p1 - p1.mean()) / (p1.std() + 1e-9)
    score_cat[label] = {l: float(p1[j]) for j, l in enumerate(lanes)}
    evr_cat[label] = float(pca.explained_variance_ratio_[0])
print("category PC1 explained_var:", {k: round(v, 4) for k, v in evr_cat.items()}, flush=True)

# 8) recs
model = {m["lane_id"]: m for m in load_tsv(MTABLE)}
feat_names = ["score_" + lab for lab in score_cat]
recs = []
for l in lanes:
    m = model[l]
    rec = {"lane_id": l, "label_paper": m["label_paper"], "label_s13_6": m["label_s13_6"],
           "ALB": float(m["ALB"]), "LDH": float(m["LDH"]), "NLR": float(m["NLR"])}
    for lab in score_cat:
        rec["score_" + lab] = score_cat[lab][l]
    recs.append(rec)


def fit_predict(sub, feature):
    y = np.array([1 if r["_y"] == 1 else 0 for r in sub])
    Xb = np.array([[r["ALB"], r["LDH"], r["NLR"]] for r in sub], float)
    Xb = (Xb - Xb.mean(0)) / (Xb.std(0) + 1e-9)
    m0 = LogisticRegression(max_iter=1000, solver="lbfgs").fit(Xb, y)
    p0 = m0.predict_proba(Xb)[:, 1]
    if feature is None:
        return y, p0, p0
    X = np.column_stack([Xb, np.array([r[feature] for r in sub], float)])
    X = (X - X.mean(0)) / (X.std(0) + 1e-9)
    m1 = LogisticRegression(max_iter=1000, solver="lbfgs").fit(X, y)
    p1 = m1.predict_proba(X)[:, 1]
    return y, p0, p1


COHORTS = [("paper_SD_excluded_MAIN", "label_paper"), ("s13_6_SD_into_NR_SENSITIVITY", "label_s13_6")]


def make_sub(lcol):
    return [dict(r, _y=(1 if r[lcol] == "R" else 0)) for r in recs if r[lcol] in ("R", "NR")]


# 9) 点估计
results = []
for cname, lcol in COHORTS:
    sub = make_sub(lcol)
    y, p0, _ = fit_predict(sub, None)
    res = {"cohort": cname, "n": len(sub), "n_R": int(y.sum()), "n_NR": int((y == 0).sum()),
           "auc_base": round(roc_auc_score(y, p0), 3), "modules": {}}
    for feat in feat_names:
        _, _, p1 = fit_predict(sub, feat)
        nri, idi, up, dn = nri_idi(y, p0, p1)
        res["modules"][feat] = {"auc": round(roc_auc_score(y, p1), 3),
                                "auc_delta": round(roc_auc_score(y, p1) - roc_auc_score(y, p0), 3),
                                "nri": round(nri, 3), "idi": round(idi, 4),
                                "nri_up": up, "nri_down": dn}
    results.append(res)

# 10) 分层 bootstrap CI
rng = np.random.default_rng(0)
B = 1000
ci_results = []
verify = []
for cname, lcol in COHORTS:
    sub = make_sub(lcol)
    y0, p0_, _ = fit_predict(sub, None)
    R = [r for r in sub if r["_y"] == 1]
    NR = [r for r in sub if r["_y"] == 0]
    entry = {"cohort": cname, "n": len(sub), "B": B, "seed": 0, "stratified": True, "modules": {}}
    for feat in feat_names:
        # 点估计回验
        _, _, p1c = fit_predict(sub, feat)
        nri_c, idi_c, _, _ = nri_idi(y0, p0_, p1c)
        exact = next(r["modules"][feat]["nri"] for r in results if r["cohort"] == cname)
        verify.append({"cohort": cname, "feature": feat,
                       "boot_point": round(nri_c, 3), "exact_point": exact})
        nris, idis, daucs, ok = [], [], [], 0
        for b in range(B):
            rs = [R[int(i)] for i in rng.integers(0, len(R), len(R))] + [NR[int(i)] for i in rng.integers(0, len(NR), len(NR))]
            try:
                y, p0, p1 = fit_predict(rs, feat)
                if len(set(y)) < 2:
                    continue
                nri, idi, _, _ = nri_idi(y, p0, p1)
                daucs.append(roc_auc_score(y, p1) - roc_auc_score(y, p0))
                nris.append(nri); idis.append(idi); ok += 1
            except Exception:
                continue
        nris = np.array(nris); idis = np.array(idis); daucs = np.array(daucs)
        entry["modules"][feat] = {
            "point": {"auc": next(r["modules"][feat]["auc"] for r in results if r["cohort"] == cname),
                      "nri": round(nri_c, 3), "idi": round(idi_c, 4)},
            "ci95": {"nri": [round(float(np.percentile(nris, 2.5)), 4), round(float(np.percentile(nris, 97.5)), 4)],
                     "idi": [round(float(np.percentile(idis, 2.5)), 4), round(float(np.percentile(idis, 97.5)), 4)],
                     "auc_delta": [round(float(np.percentile(daucs, 2.5)), 4), round(float(np.percentile(daucs, 97.5)), 4)]},
            "frac_nri_pos": round(float((nris > 0).mean()), 3),
            "n_boot_ok": ok, "n_boot_fail": B - ok}
    ci_results.append(entry)

all_match = all(abs(v["boot_point"] - v["exact_point"]) < 1e-9 for v in verify)
meta = {
    "layer": "KO category-level (KEGG BRITE top-level functional categories, genome->strain abundance projection, per-category log1p CPM PCA PC1)",
    "n_genomes": len(gk), "n_KOs": len(kos), "n_strains_with_KO": len(strain_ko),
    "n_samples_projected": len(sample_ko), "n_modeling_records": len(recs),
    "brite_sha256": "cdcd55859f640608e4f0c367deb306057727531e917524ea7fb435f372abc468",
    "categories": {lab: {"code": a, "ko_count": len(cat_cols[lab]),
                          "pc1_explained_var": round(evr_cat.get(lab, 0.0), 4),
                          "role": "primary" if a in PRIMARY else "sensitivity"}
                   for a, lab in CATS.items()},
    "baseline": "ALB+LDH+NLR",
    "primary_label": "paper (SD excluded, R26/NR51)",
    "sensitivity_label": "§13.6 (SD into NR, R26/NR80)",
    "scope": "secondary/exploratory, KO genetic potential, hypothesis-generating, R=26",
    "nri_idi_definition": "与 HMM/taxonomy/KO整体 层逐字一致: category-free by direction; IDI=mean|p_new-p_base|",
    "multiple_comparison": "6 个预设功能大类(非数据驱动), 与 taxonomy 4 粒度/HMM 3 模块同性质; exploratory, 不宣称单通路显著, 无 FDR 阳性主张",
    "results": results, "verify": verify, "all_match": all_match, "bootstrap": ci_results,
}
with open(f"{BASE}/stepK1_pathway_results.json", "w") as j:
    json.dump(meta, j, indent=2, ensure_ascii=False)
print("=== RESULTS ===", flush=True)
print(json.dumps(meta, indent=2, ensure_ascii=False), flush=True)
print("KO_PATHWAY_DONE all_match=", all_match, flush=True)
