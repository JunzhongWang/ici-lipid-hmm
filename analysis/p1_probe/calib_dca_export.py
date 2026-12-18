#!/usr/bin/env python3
"""校准曲线 + DCA 专用：重算三层样本级 y/p0/p1 并落盘，逐位复现校验。

逐字复用：
  - taxonomy (tax_model.py): CLR PC1 at F/G/S/T on model lanes
  - HMM (gunjur_A/step3_project_model.py): genome->strain->sample family CPM, ESLP A/B1/B2
  - KO (stepK1_project_model.py / stepK1_pathway_model.py): genome->strain->sample KO CPM,
        overall PC1 + 6 BRITE functional categories
  - fit_predict / nri_idi 与三层逐字一致

强校验：用落盘的 p0/p1 重算 auc_base/auc_new/nri/idi，与 calib_expected/*.json 逐位
比对（auc/nri round 3, idi round 4）；全部一致才 all_match=true。绘图只接受 all_match=true。

输出到 /data/gunjur_A/calibration_dca_predictions.json
"""
import os, csv, json, hashlib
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
GENOME_FAMILY = f"{BASE}/genome_family.tsv"
GENOME_KO = f"{BASE}/genome_ko.tsv"
BRITE = f"{BASE}/ko00001.brite"
EXPDIR = f"{BASE}/calib_expected"
OUT = f"{BASE}/calibration_dca_predictions.json"

def sha256(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()

def load_tsv(p):
    with open(p) as f:
        return list(csv.DictReader(f, delimiter="\t"))

def nri_idi(y, p_base, p_new, cutoff=0.20):
    y = np.asarray(y); n = len(y); up = down = 0
    for i in range(n):
        d = p_new[i] - p_base[i]
        if y[i] == 1:
            if d > 0: up += 1
            elif d < 0: down += 1
        else:
            if d < 0: up += 1
            elif d > 0: down += 1
    return (up - down) / n, np.mean(np.abs(p_new - p_base))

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

model = {r["lane_id"]: r for r in load_tsv(MTABLE)}
model_lanes = set(model.keys())

# ---------- 1) taxonomy CLR PC1 (tax_model.py 逐字) ----------
wb = openpyxl.load_workbook(XLSX, read_only=True, data_only=True)
ws = wb["metadata_and_clr_abundances"]
trows = list(ws.iter_rows(values_only=True))
th = [str(x) for x in trows[0]]
tlane_i = th.index("lane_id")
ranks = {"F_family": "f__", "G_genus": "g__", "S_species": "s__", "T_strain": "t__"}
tcols = {name: [i for i, x in enumerate(th) if x.startswith(pref)] for name, pref in ranks.items()}
by_lane = {}
for r in trows[1:]:
    lane = str(r[tlane_i])
    if lane in model:
        by_lane[lane] = r
X_rank = {}
for name, ci in tcols.items():
    mat = np.array([[float(r[i] or 0) for i in ci] for r in by_lane.values()], dtype=float)
    mat = np.nan_to_num(mat, nan=0.0, posinf=0.0, neginf=0.0)
    z = StandardScaler().fit_transform(mat)
    p1 = PCA(n_components=1, random_state=0).fit_transform(z).ravel()
    p1 = (p1 - p1.mean()) / (p1.std() + 1e-9)
    X_rank[name] = p1
tax_lanes = list(by_lane.keys())
print(f"[taxonomy] lanes={len(tax_lanes)}", flush=True)

# ---------- 2) genome -> strain + strain_abundances ----------
wsq = wb["strain_taxonomy_quality"]
it = wsq.iter_rows(values_only=True)
qh = next(it); qidx = {n: i for i, n in enumerate(qh)}
genome_to_strain = {}
for r in it:
    g = str(r[qidx["genome"]]).replace(".fa", "")
    genome_to_strain[g] = str(r[qidx["sTrain"]])

wsa = wb["strain_abundances"]
arows = list(wsa.iter_rows(values_only=True))
strain_cols = list(arows[0][1:])
strain_to_idx = {s: i for i, s in enumerate(strain_cols)}
abund = {r[0]: np.array([float(x or 0) for x in r[1:]], dtype=float) for r in arows[1:]}

# ---------- 3) HMM family 投影 (step3_project_model.py 逐字) ----------
gf_h, gf_rows = None, None
with open(GENOME_FAMILY) as f:
    hdr = f.readline().rstrip("\n").split("\t")
    fams = hdr[1:]
    gf = {}
    for line in f:
        p = line.rstrip("\n").split("\t")
        gf[p[0]] = np.array([int(x) for x in p[1:]], dtype=float)
strain_family = {}
for g, vec in gf.items():
    s = genome_to_strain.get(g)
    if s is None:
        base = g.replace(".strict", "").replace(".orig", "").replace(".permissive", "")
        s = genome_to_strain.get(base)
    if s is None:
        continue
    if s not in strain_family:
        strain_family[s] = np.zeros(len(fams), dtype=int)
    strain_family[s] = np.maximum(strain_family[s], vec)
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
mod_fams = {"A": A_fams, "B1": B1_fams, "B2": B2_fams}
print(f"[HMM] genomes={len(gf)} fams={len(fams)} module_counts={{k:len(v) for k,v in mod_fams.items()}}", flush=True)

# ---------- 4) KO 投影 + overall PC1 (stepK1_project_model.py 逐字) ----------
with open(GENOME_KO) as f:
    khdr = f.readline().rstrip("\n").split("\t")
    kos = khdr[1:]
    gk = {}
    for line in f:
        p = line.rstrip("\n").split("\t")
        gk[p[0]] = np.array([int(x) for x in p[1:]], dtype=float)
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
sample_ko = {}
for lane, avec in abund.items():
    out = np.zeros(len(kos), dtype=float)
    for s, kvec in strain_ko.items():
        if s in strain_to_idx:
            out += avec[strain_to_idx[s]] * kvec
    total = avec.sum()
    out = out / total * 1e6 if total > 0 else out
    sample_ko[lane] = out
ko_lanes = [l for l in sample_ko if l in model_lanes]
mat = np.array([np.log1p(sample_ko[l]) for l in ko_lanes], dtype=float)
mat = np.nan_to_num(mat, nan=0.0, posinf=0.0, neginf=0.0)
z = StandardScaler().fit_transform(mat)
pca = PCA(n_components=1, random_state=0)
ko_pc1 = pca.fit_transform(z).ravel()
ko_pc1 = (ko_pc1 - ko_pc1.mean()) / (ko_pc1.std() + 1e-9)
score_KO = {l: float(ko_pc1[j]) for j, l in enumerate(ko_lanes)}
print(f"[KO] genomes={len(gk)} KOs={len(kos)} lanes={len(ko_lanes)} evr={pca.explained_variance_ratio_[0]:.4f}", flush=True)

# ---------- 5) KO 功能大类 PC1 (stepK1_pathway_model.py 逐字) ----------
CATS = {
    "09100": "Metabolism",
    "09120": "Genetic_Info_Processing",
    "09130": "Environmental_Info_Processing",
    "09140": "Cellular_Processes",
    "09150": "Organismal_Systems",
    "09160": "Human_Diseases",
}
curA = None
ko2A = defaultdict(set)
import re
with open(BRITE) as f:
    for line in f:
        s = line.rstrip()
        m = re.match(r"^A(\d{5})\s+", s)
        if m:
            curA = m.group(1); continue
        m = re.match(r"^D\s+(K\d+)\s", s)
        if m and curA:
            ko2A[m.group(1)].add(curA)
cat_cols = {}
for a, label in CATS.items():
    cols = [j for j, k in enumerate(kos) if a in ko2A.get(k.replace("ko:", ""), ())]
    cat_cols[label] = cols
score_cat = {}
for label, cols in cat_cols.items():
    if len(cols) < 2:
        continue
    cmat = np.array([np.log1p(sample_ko[l][cols]) for l in ko_lanes], dtype=float)
    cmat = np.nan_to_num(cmat, nan=0.0, posinf=0.0, neginf=0.0)
    cz = StandardScaler().fit_transform(cmat)
    cp = PCA(n_components=1, random_state=0).fit_transform(cz).ravel()
    cp = (cp - cp.mean()) / (cp.std() + 1e-9)
    score_cat[label] = {l: float(cp[j]) for j, l in enumerate(ko_lanes)}
print(f"[KO-cat] categories={list(score_cat.keys())}", flush=True)

# ---------- 6) 组装 recs：每层用自己的 lane 顺序（与原脚本一致）----------
def base_rec(lane):
    m = model[lane]
    return {"lane_id": lane, "label_paper": m["label_paper"], "label_s13_6": m["label_s13_6"],
            "ALB": float(m["ALB"]), "LDH": float(m["LDH"]), "NLR": float(m["NLR"])}

# taxonomy recs (tax_model.py)
tax_recs = []
for j, lane in enumerate(tax_lanes):
    r = base_rec(lane)
    for name in ranks:
        r["score_" + name] = float(X_rank[name][j])
    tax_recs.append(r)
# HMM recs (step3: 循环 model_rows, lane in sample_family)
hmm_recs = []
for m in load_tsv(MTABLE):
    lane = m["lane_id"]
    if lane not in sample_family:
        continue
    r = base_rec(lane)
    sf = sample_family[lane]
    for name, fl in mod_fams.items():
        if fl:
            fi = [fams.index(f) for f in fl]
            r["ESLP_" + name] = float(np.log1p(sf[fi]).mean())
        else:
            r["ESLP_" + name] = 0.0
    hmm_recs.append(r)
# KO recs (stepK1)
ko_recs = []
for l in ko_lanes:
    r = base_rec(l)
    r["score_KO"] = score_KO[l]
    ko_recs.append(r)
# KO category recs (stepK1_pathway)
kocat_recs = []
for l in ko_lanes:
    r = base_rec(l)
    for lab in score_cat:
        r["score_" + lab] = score_cat[lab][l]
    kocat_recs.append(r)

# ---------- 7) expected ----------
exp_tax = json.load(open(f"{EXPDIR}/tax_results.json"))
exp_hmm = json.load(open(f"{EXPDIR}/step3_results.json"))
exp_ko = json.load(open(f"{EXPDIR}/stepK1_results.json"))
exp_kocat = json.load(open(f"{EXPDIR}/stepK1_pathway_results.json"))

def eres(exp, cohort):
    return next(r for r in exp["results"] if r["cohort"] == cohort)

COHORTS = [("paper_SD_excluded_MAIN", "label_paper"),
           ("s13_6_SD_into_NR_SENSITIVITY", "label_s13_6")]

# 每个表征：(recs, feature_field, expected_extractor)
# expected_extractor(cohort) -> dict(auc_base,auc_new,nri,idi)
def mk_tax(rank):
    return lambda c: {"auc_base": eres(exp_tax, c)["auc_base"],
                      "auc_new": eres(exp_tax, c)["auc_" + rank],
                      "nri": eres(exp_tax, c)["nri_" + rank],
                      "idi": eres(exp_tax, c)["idi_" + rank]}
def mk_hmm(mod):
    return lambda c: {"auc_base": eres(exp_hmm, c)["auc_base"],
                      "auc_new": eres(exp_hmm, c)["auc_" + mod],
                      "nri": eres(exp_hmm, c)["nri_" + mod],
                      "idi": eres(exp_hmm, c)["idi_" + mod]}
def mk_ko():
    return lambda c: {"auc_base": eres(exp_ko, c)["auc_base"],
                      "auc_new": eres(exp_ko, c)["auc_KO"],
                      "nri": eres(exp_ko, c)["nri_KO"],
                      "idi": eres(exp_ko, c)["idi_KO"]}
def mk_kocat(lab):
    def f(c):
        m = eres(exp_kocat, c)["modules"]["score_" + lab]
        return {"auc_base": eres(exp_kocat, c)["auc_base"],
                "auc_new": m["auc"], "nri": m["nri"], "idi": m["idi"]}
    return f

FEATURES = []
for rank in ranks:
    FEATURES.append(("taxonomy_" + rank, tax_recs, "score_" + rank, mk_tax(rank), "taxonomy"))
for mod in ["A", "B1", "B2"]:
    FEATURES.append(("HMM_" + mod, hmm_recs, "ESLP_" + mod, mk_hmm(mod), "HMM"))
FEATURES.append(("KO_overall_PC1", ko_recs, "score_KO", mk_ko(), "KO"))
for lab in score_cat:
    FEATURES.append(("KO_" + lab, kocat_recs, "score_" + lab, mk_kocat(lab), "KO"))

# ---------- 8) 计算 + 逐位校验 ----------
out = {"meta": {
    "purpose": "calibration curves + DCA sample-level predictions; all_match gate",
    "generated": "2026-12-18",
    "baseline": "ALB+LDH+NLR (gammaGT voided)",
    "model": "LogisticRegression(max_iter=1000, solver=lbfgs); features z-scored within cohort",
    "nri_idi": "category-free by direction; IDI=mean|p_new-p_base| (逐字复用)",
    "primary_label": "paper (SD excluded, R26/NR51)",
    "sensitivity_label": "§13.6 (SD into NR, R26/NR80)",
    "code_sha256": sha256(os.path.abspath(__file__)),
    "input_sha256": {os.path.basename(p): sha256(p) for p in
                     [XLSX, MTABLE, GENOME_FAMILY, GENOME_KO, BRITE]},
    "verification": "auc/nri round 3, idi round 4; vs calib_expected/*.json",
    "scope": "secondary/exploratory, genetic potential, hypothesis-generating, R=26",
}, "cohorts": {}}

all_match = True
for cname, lcol in COHORTS:
    centry = {"features": {}}
    for feat_name, recs, field, expected_fn, layer in FEATURES:
        sub = [dict(r, _y=(1 if r[lcol] == "R" else 0)) for r in recs if r[lcol] in ("R", "NR")]
        y, p0, p1 = fit_predict(sub, field)
        auc_base = round(float(roc_auc_score(y, p0)), 3)
        auc_new = round(float(roc_auc_score(y, p1)), 3)
        nri, idi = nri_idi(y, p0, p1)
        nri = round(float(nri), 3); idi = round(float(idi), 4)
        exp = expected_fn(cname)
        match = (auc_base == exp["auc_base"] and auc_new == exp["auc_new"]
                 and nri == exp["nri"] and idi == exp["idi"])
        all_match &= match
        centry["features"][feat_name] = {
            "layer": layer, "field": field,
            "n": len(sub), "n_R": int(y.sum()), "n_NR": int((y == 0).sum()),
            "lane_ids": [r["lane_id"] for r in sub],
            "y": [int(v) for v in y],
            "p0": [round(float(v), 10) for v in p0],
            "p1": [round(float(v), 10) for v in p1],
            "auc_base": auc_base, "auc_new": auc_new, "nri": nri, "idi": idi,
            "expected": exp, "match": match,
        }
    out["cohorts"][cname] = centry
    print(f"[{cname}] n={len(sub)} features={len(centry['features'])} "
          f"matches={sum(v['match'] for v in centry['features'].values())}/{len(centry['features'])}", flush=True)

out["all_match"] = bool(all_match)
with open(OUT, "w") as f:
    json.dump(out, f, indent=2, ensure_ascii=False)
print("ALL_MATCH =", all_match, flush=True)
print("WROTE", OUT, os.path.getsize(OUT), "bytes", flush=True)
if not all_match:
    print("!!! MISMATCH DETAILS !!!", flush=True)
    for c, ce in out["cohorts"].items():
        for fn, v in ce["features"].items():
            if not v["match"]:
                print(f"  {c} {fn}: got auc_base={v['auc_base']} auc={v['auc_new']} nri={v['nri']} idi={v['idi']} "
                      f"| exp {v['expected']}", flush=True)
