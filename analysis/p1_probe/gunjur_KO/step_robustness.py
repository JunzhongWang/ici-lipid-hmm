#!/usr/bin/env python3
"""证伪稳健性整合脚本: 标签置换(扰动Y, 按癌种分层) + 阴性对照(扰动X).

两项共用同一评分管线/评估框架, 一次运行, 杜绝口径漂移.

同源保证(逐字复用三个已执行脚本):
  - 评分: taxonomy CLR-PC1 / KO log1p-CPM-PC1 / HMM genome->strain->family log1p均值
  - 基线 = ALB+LDH+NLR, StandardScaler, LogisticRegression(max_iter=1000, solver=lbfgs)
  - nri_idi category-free by direction, cutoff=0.20; IDI=mean|dp|  (与 step3 逐字一致)
  - 双口径: paper(SD排除,R26/NR51) 主; §13.6(SD并入NR,R26/NR80) 敏感

设计:
  1) 统一评分: lane -> 各模块/粒度样本级评分 (三层共用同一管线)
  2) 质量闸: 重算真实标签点估计NRI, 与 tax_results/step3_results/stepK1_results
     逐位比对, all_match=true 才继续; 否则 raise, 不输出任何结论
  3) 标签置换: 按 histology 分层, 层内随机打乱 R/NR 标签 5000 次(seed=0, per-feature re-seed),
     每口径每特征重算 NRI -> 零分布; 经验p(双尾)=(1+#{|null|>=|obs|})/(B+1)
  4) 阴性对照: module D 非脂轴基因集(方案§13.2 "不入评分") + 随机3-family伪集(seed=0),
     走同一投影/评分/建模, 看其 NRI 是否也"显著"

scope: secondary/exploratory, genetic potential, hypothesis-generating, R=26.
不删任何文件. env: /data/venv/bin/python3
"""
import csv, json, hashlib
import numpy as np
import openpyxl
from sklearn.decomposition import PCA
from sklearn.preprocessing import StandardScaler
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score

BASE = "/data/gunjur_A"
HERE = "/data/gunjur_A_input"
XLSX = f"{HERE}/gj_MOESM3_springer.xlsx"
MTABLE = f"{HERE}/gunjur_modeling_table.tsv"
OUT = f"{BASE}/step_robustness.json"


def sha256(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for c in iter(lambda: f.read(1 << 20), b""):
            h.update(c)
    return h.hexdigest()


def load_tsv(p):
    with open(p) as f:
        return list(csv.DictReader(f, delimiter="\t"))


def load_matrix_tsv(p):
    with open(p) as f:
        rd = csv.reader(f, delimiter="\t")
        hd = next(rd)
        d = {r[0]: np.array([int(x) for x in r[1:]], dtype=int) for r in rd}
    return hd[1:], d


def nri_idi(y, p_base, p_new, cutoff=0.20):
    """与 step3_project_model.py nri_idi 逐字一致。"""
    y = np.asarray(y)
    n = len(y)
    up = down = 0
    for i in range(n):
        d = p_new[i] - p_base[i]
        if y[i] == 1:
            if d > 0:
                up += 1
            elif d < 0:
                down += 1
        else:
            if d < 0:
                up += 1
            elif d > 0:
                down += 1
    nri = (up - down) / n
    idi = np.mean(np.abs(p_new - p_base))
    return nri, idi, up, down


model = {r["lane_id"]: r for r in load_tsv(MTABLE)}
print(f"modeling table: {len(model)} lanes", flush=True)

# ---------------- taxonomy: CLR 丰度 PC1 (科/属/种/株) ----------------
wb = openpyxl.load_workbook(XLSX, read_only=True, data_only=True)
ws = wb["metadata_and_clr_abundances"]
rows = list(ws.iter_rows(values_only=True))
h = [str(x) for x in rows[0]]
lane_i = h.index("lane_id")
ranks = {"F_family": "f__", "G_genus": "g__", "S_species": "s__", "T_strain": "t__"}
cols = {name: [i for i, x in enumerate(h) if x.startswith(pref)] for name, pref in ranks.items()}
by_lane = {str(r[lane_i]): r for r in rows[1:] if str(r[lane_i]) in model}
X_rank = {}
for name, ci in cols.items():
    mat = np.array([[float(r[i] or 0) for i in ci] for r in by_lane.values()], dtype=float)
    mat = np.nan_to_num(mat, nan=0.0, posinf=0.0, neginf=0.0)
    z = StandardScaler().fit_transform(mat)
    p1 = PCA(n_components=1, random_state=0).fit_transform(z).ravel()
    p1 = (p1 - p1.mean()) / (p1.std() + 1e-9)
    X_rank[name] = {l: float(p1[j]) for j, l in enumerate(by_lane.keys())}
print(f"taxonomy CLR-PC1: {len(by_lane)} lanes", flush=True)

# ---------------- genome x family / KO 矩阵 ----------------
fams, gf = load_matrix_tsv(f"{BASE}/genome_family.tsv")
kos, gk = load_matrix_tsv(f"{BASE}/genome_ko.tsv")
print(f"family matrix: {len(gf)}x{len(fams)}; KO matrix: {len(gk)}x{len(kos)}", flush=True)

# genome->strain + strain_abundances
wb2 = openpyxl.load_workbook(XLSX, read_only=True, data_only=True)
it = wb2["strain_taxonomy_quality"].iter_rows(values_only=True)
hh = next(it)
idx = {n: i for i, n in enumerate(hh)}
genome_to_strain = {str(r[idx["genome"]]).replace(".fa", ""): str(r[idx["sTrain"]]) for r in it}
rows2 = list(wb2["strain_abundances"].iter_rows(values_only=True))
strain_cols = list(rows2[0][1:])
strain_to_idx = {s: i for i, s in enumerate(strain_cols)}
abund = {r[0]: np.array([float(x or 0) for x in r[1:]], dtype=float) for r in rows2[1:]}


def project(gmat, feat_names):
    strain_feat = {}
    matched = 0
    for g, vec in gmat.items():
        s = genome_to_strain.get(g)
        if s is None:
            base = g.replace(".strict", "").replace(".orig", "").replace(".permissive", "")
            s = genome_to_strain.get(base)
        if s is None:
            continue
        matched += 1
        if s not in strain_feat:
            strain_feat[s] = np.zeros(len(feat_names), dtype=int)
        strain_feat[s] = np.maximum(strain_feat[s], vec)
    out = {}
    for lane, avec in abund.items():
        v = np.zeros(len(feat_names), dtype=float)
        for s, fvec in strain_feat.items():
            if s in strain_to_idx:
                v += avec[strain_to_idx[s]] * fvec
        total = avec.sum()
        v = v / total * 1e6 if total > 0 else v
        out[lane] = v
    return out, len(strain_feat), matched


sample_family, n_sf, m_fam = project(gf, fams)
sample_ko, n_sk, m_ko = project(gk, kos)
fi = {f: i for i, f in enumerate(fams)}
print(f"projection: family strains={n_sf} genomes_matched={m_fam}; KO strains={n_sk} genomes_matched={m_ko}; lanes={len(sample_family)}", flush=True)

# ---------------- HMM 模块 (与 step3 逐字一致) ----------------
A_fams = [f for f in fams if f.startswith("Bai") or f.startswith("BSH") or "hsdh" in f.lower()]
B1_fams = [f for f in fams if f in ("cysC", "cysD", "BtSULT")]
B2_fams = [f for f in fams if f.lower() in ("kstd", "ksha", "hsa", "cyp125", "chod", "cypc") or f.lower().startswith("hsa")]
# 阴性对照 module D 非脂轴 (方案§13.2 "不入评分")
NEG_fams = [f for f in fams if f.lower().startswith(("nuo", "nqr", "men", "mqn"))
            or f in ("ribE", "sdhA", "tpiA", "gadA", "cutC", "cutD")]
rng_pick = np.random.default_rng(0)
true_set = set(A_fams) | set(B1_fams) | set(B2_fams) | set(NEG_fams)
pool = [f for f in fams if f not in true_set]
RAND_fams = [str(x) for x in rng_pick.choice(pool, size=3, replace=False)]
print(f"HMM modules: A={len(A_fams)} B1={len(B1_fams)} B2={len(B2_fams)} NEG_D={len(NEG_fams)} RAND={RAND_fams}", flush=True)


def fam_score(lane, fl):
    idx = [fi[f] for f in fl]
    return float(np.log1p(sample_family[lane][idx]).mean()) if idx else 0.0


# ---------------- KO-PC1 (与 stepK1 逐字一致) ----------------
ko_lanes = [l for l in sample_ko if l in model]
mat_ko = np.array([np.log1p(sample_ko[l]) for l in ko_lanes], dtype=float)
mat_ko = np.nan_to_num(mat_ko, nan=0.0, posinf=0.0, neginf=0.0)
z_ko = StandardScaler().fit_transform(mat_ko)
pca_ko = PCA(n_components=1, random_state=0)
p1_ko = pca_ko.fit_transform(z_ko).ravel()
p1_ko = (p1_ko - p1_ko.mean()) / (p1_ko.std() + 1e-9)
score_ko = {l: float(p1_ko[j]) for j, l in enumerate(ko_lanes)}
evr_ko = float(pca_ko.explained_variance_ratio_[0])
print(f"KO-PC1 explained_var={evr_ko:.4f}", flush=True)

# ---------------- 统一 recs ----------------
FEATURES = ["F_family", "G_genus", "S_species", "T_strain",
            "ESLP_A", "ESLP_B1", "ESLP_B2", "score_KO",
            "NEG_D", "RAND_3"]
recs = []
for lane in by_lane:
    m = model[lane]
    r = {"lane_id": lane, "label_paper": m["label_paper"], "label_s13_6": m["label_s13_6"],
         "histology": m["histology"],
         "ALB": float(m["ALB"]), "LDH": float(m["LDH"]), "NLR": float(m["NLR"])}
    for name in ranks:
        r[name] = X_rank[name][lane]
    for nm, fl in [("ESLP_A", A_fams), ("ESLP_B1", B1_fams), ("ESLP_B2", B2_fams),
                   ("NEG_D", NEG_fams), ("RAND_3", RAND_fams)]:
        r[nm] = fam_score(lane, fl)
    r["score_KO"] = score_ko.get(lane, 0.0)
    recs.append(r)
print(f"recs: {len(recs)}", flush=True)


def fit_predict(sub, feature):
    y = np.array([1 if r["_y"] == 1 else 0 for r in sub])
    Xb = np.array([[r["ALB"], r["LDH"], r["NLR"]] for r in sub], float)
    Xb = (Xb - Xb.mean(0)) / (Xb.std(0) + 1e-9)
    m0 = LogisticRegression(max_iter=1000, solver="lbfgs").fit(Xb, y)
    p0 = m0.predict_proba(Xb)[:, 1]
    X = np.column_stack([Xb, np.array([r[feature] for r in sub], float)])
    X = (X - X.mean(0)) / (X.std(0) + 1e-9)
    m1 = LogisticRegression(max_iter=1000, solver="lbfgs").fit(X, y)
    p1 = m1.predict_proba(X)[:, 1]
    return y, p0, p1


COHORTS = [("paper_SD_excluded_MAIN", "label_paper"), ("s13_6_SD_into_NR_SENSITIVITY", "label_s13_6")]


def make_sub(lcol):
    return [dict(r, _y=(1 if r[lcol] == "R" else 0)) for r in recs if r[lcol] in ("R", "NR")]


# ---------------- 质量闸: 重算观察点估计NRI ----------------
obs = {}
for cname, lcol in COHORTS:
    sub = make_sub(lcol)
    y, p0, _ = fit_predict(sub, FEATURES[0])  # p0 与 feature 无关
    obs[cname] = {}
    for feat in FEATURES:
        _, _, p1 = fit_predict(sub, feat)
        nri, idi, _, _ = nri_idi(y, p0, p1)
        obs[cname][feat] = round(float(nri), 3)

ref = {
    "ESLP_A": ("step3_results.json", "nri_A"),
    "ESLP_B1": ("step3_results.json", "nri_B1"),
    "ESLP_B2": ("step3_results.json", "nri_B2"),
    "score_KO": ("stepK1_results.json", "nri_KO"),
    "F_family": ("tax_results.json", "nri_F_family"),
    "G_genus": ("tax_results.json", "nri_G_genus"),
    "S_species": ("tax_results.json", "nri_S_species"),
    "T_strain": ("tax_results.json", "nri_T_strain"),
}
ref_cache = {fn: json.load(open(f"{BASE}/{fn}")) for fn in {v[0] for v in ref.values()}}


def ref_nri(fn, key, cname):
    for rr in ref_cache[fn]["results"]:
        cn = rr["cohort"]
        if (cname.startswith("paper") and cn.startswith("paper")) or (cname.startswith("s13") and cn.startswith("s13")):
            return rr[key]
    return None


verify = []
all_match = True
for cname in obs:
    for feat, (fn, key) in ref.items():
        rn = ref_nri(fn, key, cname)
        ok = (rn is not None and abs(obs[cname][feat] - rn) < 1e-9)
        verify.append({"cohort": cname, "feature": feat,
                       "recomputed": obs[cname][feat], "reported": rn, "match": bool(ok)})
        if not ok:
            all_match = False
print("QUALITY GATE all_match:", all_match, flush=True)
for v in verify:
    if not v["match"]:
        print("  MISMATCH:", v, flush=True)
if not all_match:
    raise RuntimeError("quality gate FAILED: recomputed point NRI != reported; abort before any conclusion")

# ---------------- 标签置换 (扰动Y, 按histology分层) ----------------
B_PERM = 5000
rng = np.random.default_rng(0)


def stratified_permute(sub, rng):
    strata = {}
    for r in sub:
        strata.setdefault(r["histology"], []).append(r)
    out = []
    for _, rs in strata.items():
        ys = np.array([r["_y"] for r in rs])
        perm = ys[rng.permutation(len(ys))]
        for r, yy in zip(rs, perm):
            out.append(dict(r, _y=int(yy)))
    return out


perm_results = []
for cname, lcol in COHORTS:
    sub = make_sub(lcol)
    y, p0, _ = fit_predict(sub, FEATURES[0])
    entry = {"cohort": cname, "n": len(sub), "B_perm": B_PERM, "seed": 0,
             "stratified_by": "histology", "features": {}}
    for feat in FEATURES:
        rng = np.random.default_rng(0)  # per-feature seed, 与 tax_perm_rerun 逐字一致
        _, _, p1 = fit_predict(sub, feat)
        nri_o, idi_o, _, _ = nri_idi(y, p0, p1)
        null = []
        for _ in range(B_PERM):
            sp = stratified_permute(sub, rng)
            try:
                yy, pp0, pp1 = fit_predict(sp, feat)
                if len(set(yy)) < 2:
                    continue
                n, _, _, _ = nri_idi(yy, pp0, pp1)
                null.append(n)
            except Exception:
                continue
        null = np.array(null)
        obs_v = abs(obs[cname][feat])
        emp_p = (1 + int((np.abs(null) >= obs_v).sum())) / (len(null) + 1)
        entry["features"][feat] = {
            "obs_nri": obs[cname][feat],
            "null_mean": round(float(null.mean()), 4),
            "null_sd": round(float(null.std()), 4),
            "null_q025": round(float(np.percentile(null, 2.5)), 4),
            "null_q975": round(float(np.percentile(null, 97.5)), 4),
            "null_abs_p95": round(float(np.percentile(np.abs(null), 95)), 4),
            "emp_p_two_sided": round(float(emp_p), 4),
            "n_perm_ok": len(null),
        }
    perm_results.append(entry)

# ---------------- 阴性对照 (扰动X) ----------------
neg_control = {}
for e in perm_results:
    cn = e["cohort"]
    neg_control[cn] = {
        "NEG_D": {"obs_nri": e["features"]["NEG_D"]["obs_nri"],
                  "emp_p": e["features"]["NEG_D"]["emp_p_two_sided"]},
        "RAND_3": {"obs_nri": e["features"]["RAND_3"]["obs_nri"],
                   "emp_p": e["features"]["RAND_3"]["emp_p_two_sided"]},
        "ESLP_A_ref": {"obs_nri": e["features"]["ESLP_A"]["obs_nri"],
                       "emp_p": e["features"]["ESLP_A"]["emp_p_two_sided"]},
        "G_genus_ref": {"obs_nri": e["features"]["G_genus"]["obs_nri"],
                        "emp_p": e["features"]["G_genus"]["emp_p_two_sided"]},
    }

out = {
    "script": "step_robustness.py",
    "scope": "secondary/exploratory, genetic potential, hypothesis-generating, R=26; negative-control + label-permutation falsification",
    "baseline": "ALB+LDH+NLR",
    "nri_idi_definition": "category-free by direction; IDI=mean|dp|; cutoff=0.20",
    "cohorts": [c[0] for c in COHORTS],
    "features": FEATURES,
    "module_defs": {"A": A_fams, "B1": B1_fams, "B2": B2_fams, "NEG_D": NEG_fams, "RAND_3": RAND_fams},
    "projection_stats": {"family_strains": n_sf, "family_genomes_matched": m_fam,
                         "ko_strains": n_sk, "ko_genomes_matched": m_ko,
                         "ko_pc1_explained_var": round(evr_ko, 4)},
    "quality_gate": {"all_match": all_match, "verify": verify},
    "observed_nri": obs,
    "permutation": perm_results,
    "negative_control": neg_control,
    "sha256_inputs": {p: sha256(p) for p in [XLSX, MTABLE, f"{BASE}/genome_family.tsv", f"{BASE}/genome_ko.tsv"]},
    "env": {"sklearn": __import__("sklearn").__version__, "numpy": np.__version__},
}
with open(OUT, "w") as f:
    json.dump(out, f, indent=2, ensure_ascii=False)
print("=== PERM SUMMARY (obs NRI -> emp p -> null_abs_p95) ===", flush=True)
for e in perm_results:
    for feat, v in e["features"].items():
        print(f"  {e['cohort'][:10]} {feat:12s} obs={v['obs_nri']:+.3f} emp_p={v['emp_p_two_sided']:.3f} null95%={v['null_abs_p95']:.3f}", flush=True)
print("SAVED:", OUT, flush=True)
