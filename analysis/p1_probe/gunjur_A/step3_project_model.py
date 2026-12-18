#!/usr/bin/env python3
"""路线A step3: genome x family 投影到样本 + paper/§13.6 双口径 ESLP 模块 NRI/IDI.
严格遵循 §13.6: secondary/exploratory, 平行不嵌套不替代主模型, genetic-potential 限定.
基线 = ALB+LDH+NLR (γGT已作废). 模块: A=27BA, B1=cysC/cysD/BtSULT, B2=甾醇环降解.
主口径 = paper (SD排除, R26/NR51); 敏感 = §13.6 (SD并入NR, R26/NR80).
"""
import os, csv, json, numpy as np
from collections import defaultdict

BASE = "/data/gunjur_A"
HERE = "/data/gunjur_A_input"

def load_tsv(p):
    with open(p) as f:
        r = csv.reader(f, delimiter="\t")
        h = next(r)
        return h, [dict(zip(h, row)) for row in r]

# 1) 读 genome x family 二元矩阵
gf_h, gf_rows = load_tsv(f"{BASE}/genome_family.tsv")
fams = gf_h[1:]
gf = {r["genome"]: np.array([int(r[f]) for f in fams]) for r in gf_rows}
print(f"genome x family: {len(gf)} genomes x {len(fams)} families", flush=True)

# 2) 读 strain_taxonomy_quality: genome文件名 -> sTrain
wb_rows = None
try:
    import openpyxl
    wb = openpyxl.load_workbook(f"{HERE}/gj_MOESM3_springer.xlsx", read_only=True, data_only=True)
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
except Exception as e:
    print(f"ERROR reading taxonomy: {e}", flush=True)
    raise

# 3) 读 strain_abundances: lane x strain (原始count)
wb2 = openpyxl.load_workbook(f"{HERE}/gj_MOESM3_springer.xlsx", read_only=True, data_only=True)
ws2 = wb2["strain_abundances"]
it2 = ws2.iter_rows(values_only=True)
h2 = next(it2)
lanes = [r[0] for r in it2]
# 重新读(上面it2已耗尽)
ws2 = wb2["strain_abundances"]
rows2 = list(ws2.iter_rows(values_only=True))
h2 = rows2[0]
strain_cols = list(h2[1:])
abund = {}
for r in rows2[1:]:
    abund[r[0]] = np.array([float(x or 0) for x in r[1:]], dtype=float)
print(f"abundance: {len(abund)} lanes x {len(strain_cols)} strains", flush=True)

# 4) 构建 strain -> family 向量 (同一菌株多基因组取并集/最大)
# genome文件名(去.fa) 与 gf的key对应; gf key来自蛋白头 genome__contig__j 的第一段=基因组文件名去后缀
strain_family = {}
match_stat = defaultdict(int)
for g, vec in gf.items():
    # gf key 形如 '43404_1#100_bin.11.strict' (蛋白头里去.fa后完整名, __分割第一段)
    s = genome_to_strain.get(g)
    if s is None:
        # 尝试去掉 .strict/.orig/.permissive 后缀
        base = g.replace(".strict", "").replace(".orig", "").replace(".permissive", "")
        s = genome_to_strain.get(base)
        match_stat["suffix_retry"] += 1
    else:
        match_stat["direct"] += 1
    if s is None:
        match_stat["unmatched"] += 1
        continue
    if s not in strain_family:
        strain_family[s] = np.zeros(len(fams), dtype=int)
    strain_family[s] = np.maximum(strain_family[s], vec)
print(f"strain_family: {len(strain_family)} strains matched; stats={dict(match_stat)}", flush=True)

# 5) 投影: 样本family丰度 = Σ_strain abundance[strain] * strain_carries[family]
# 只保留在strain_cols里且被注释到family的菌株
strain_to_idx = {s: i for i, s in enumerate(strain_cols)}
sample_family = {}
for lane, avec in abund.items():
    out = np.zeros(len(fams), dtype=float)
    for s, fvec in strain_family.items():
        if s in strain_to_idx:
            out += avec[strain_to_idx[s]] * fvec
    total = avec.sum()
    out = out / total * 1e6 if total > 0 else out  # CPM
    sample_family[lane] = out
print(f"projected: {len(sample_family)} samples", flush=True)

# 6) 模块评分: 每个模块 = 其family的样本丰度取log1p后z-score均值 (genetic potential)
fam_set = set(fams)
A_fams = [f for f in fams if f.startswith("Bai") or f.startswith("BSH") or "hsdh" in f.lower()]
B1_fams = [f for f in fams if f in ("cysC", "cysD", "BtSULT")]
B2_fams = [f for f in fams if f.lower() in ("kstd","ksha","hsa","cyp125","chod","cypc") or f.lower().startswith("hsa")]
print(f"module families: A={len(A_fams)} B1={len(B1_fams)} B2={len(B2_fams)}", flush=True)

# 7) 合并建模表 (lane_id -> 样本family评分 + 临床变量)
_, model_rows = load_tsv(f"{HERE}/gunjur_modeling_table.tsv")
# 注意: 建模表在HERE里? 实际gunjur_modeling_table.tsv在p1_probe, 已被打进tar到HERE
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
            v = np.log1p(sf[fi]).mean()
            rec[f"ESLP_{name}"] = v
        else:
            rec[f"ESLP_{name}"] = 0.0
    recs.append(rec)
print(f"modeling records: {len(recs)}", flush=True)

# 8) 统计建模: NRI/IDI over 基线(ALB/LDH/NLR)
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score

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
    # 基线
    m0 = LogisticRegression(max_iter=1000).fit(X_base, y)
    p0 = m0.predict_proba(X_base)[:, 1]
    res["auc_base"] = round(roc_auc_score(y, p0), 3)
    # gatekeeping A -> B1 -> B2, 每次只加一个模块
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
    "n_genomes": len(gf),
    "n_families": len(fams),
    "n_strains_with_family": len(strain_family),
    "n_samples_projected": len(sample_family),
    "n_modeling_records": len(recs),
    "module_family_counts": {"A": len(A_fams), "B1": len(B1_fams), "B2": len(B2_fams)},
    "baseline": "ALB+LDH+NLR (γGT作废)",
    "primary_label": "paper (SD排除, R26/NR51)",
    "sensitivity_label": "§13.6 (SD并入NR, R26/NR80)",
    "scope": "secondary/exploratory, genetic-potential only, hypothesis-generating",
    "results": results,
}
with open(f"{BASE}/step3_results.json", "w") as j:
    json.dump(meta, j, indent=2, ensure_ascii=False)
print(json.dumps(meta, indent=2, ensure_ascii=False), flush=True)
