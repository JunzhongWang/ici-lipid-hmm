#!/usr/bin/env python3
"""三层头对头 —— taxonomy 层（样本级 CLR 丰度，Gunjur xlsx 现成数据）。

严格复用路线A step3/step4 的评估框架，保证与 HMM 层可直接对比：
  - 基线 = ALB+LDH+NLR（γGT作废），标准化后 LogisticRegression(max_iter=1000, solver=lbfgs)
  - 双口径：paper (SD排除, R26/NR51) 主；§13.6 (SD并入NR, R26/NR80) 敏感
  - nri_idi 与 step3 逐字一致（category-free by direction；IDI=mean|Δp|）
  - 分层 bootstrap（按 R/NR，B=1000，seed=0，percentile CI），回验点估计 all_match
  - gatekeeping：四个分类粒度(科f/属g/种s/株t)各自作为单维度表征加到基线

表征定义（对齐原文 hyperparam_tuning 的 ^f__/^g__/^s__/^t__ 特征集）：
  每个粒度取该粒度全部 CLR 特征矩阵的 PC1（解释方差最大方向）作为单维度
  taxonomy genetic-potential 评分，z-score 后入模。PC1 方向固定用全样本拟合后
  统一施加，避免在 R/NR 组内分别定向（scipy/sklearn PCA 在标准化 CLR 上）。

scope: secondary/exploratory, taxonomy genetic potential, hypothesis-generating, R=26.
"""
import os, csv, json
import numpy as np
import openpyxl
from sklearn.decomposition import PCA
from sklearn.preprocessing import StandardScaler
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)  # p1_probe
XLSX = os.path.join(ROOT, "..", "f1_probe", "raw", "gj_MOESM3_springer.xlsx")
MTABLE = os.path.join(ROOT, "gunjur_modeling_table.tsv")

def load_tsv(p):
    with open(p) as f:
        r = csv.DictReader(f, delimiter="\t")
        return list(r)

def nri_idi(y, p_base, p_new, cutoff=0.20):
    """与 step3_project_model.py nri_idi 逐字一致。"""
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

# 1) 建模表 lane_id -> 标签/临床
model = {r["lane_id"]: r for r in load_tsv(MTABLE)}

# 2) 读 CLR 丰度表
wb = openpyxl.load_workbook(XLSX, read_only=True, data_only=True)
ws = wb["metadata_and_clr_abundances"]
rows = list(ws.iter_rows(values_only=True))
h = [str(x) for x in rows[0]]
lane_i = h.index("lane_id")
clin = {k: h.index("c__"+k) for k in ("ALB","LDH","NLR") if "c__"+k in h}

ranks = {"F_family":"f__", "G_genus":"g__", "S_species":"s__", "T_strain":"t__"}
cols = {name:[i for i,x in enumerate(h) if x.startswith(pref)] for name,pref in ranks.items()}

# lane 行
by_lane = {}
for r in rows[1:]:
    lane = str(r[lane_i])
    if lane in model:
        by_lane[lane] = r

# 3) 全样本 PC1 评分（每个粒度）
X_rank = {}
for name, ci in cols.items():
    mat = np.array([[float(r[i] or 0) for i in ci] for r in by_lane.values()], dtype=float)
    mat = np.nan_to_num(mat, nan=0.0, posinf=0.0, neginf=0.0)
    # 标准化后 PCA(1)；PC1 方向在全样本固定
    z = StandardScaler().fit_transform(mat)
    p1 = PCA(n_components=1, random_state=0).fit_transform(z).ravel()
    p1 = (p1 - p1.mean())/(p1.std()+1e-9)
    X_rank[name] = p1
lanes = list(by_lane.keys())
print("lanes:", len(lanes), "| PC1 scores:", {k:round(float(v.std()),3) for k,v in X_rank.items()}, flush=True)

# 4) 组装 recs
recs = []
for j, lane in enumerate(lanes):
    m = model[lane]
    rec = {"lane_id":lane, "label_paper":m["label_paper"], "label_s13_6":m["label_s13_6"],
           "ALB":float(m["ALB"]), "LDH":float(m["LDH"]), "NLR":float(m["NLR"])}
    for name in ranks:
        rec["score_"+name] = float(X_rank[name][j])
    recs.append(rec)

def fit_predict(sub, feature):
    y = np.array([1 if r["_y"]==1 else 0 for r in sub])
    Xb = np.array([[r["ALB"],r["LDH"],r["NLR"]] for r in sub], float)
    Xb = (Xb-Xb.mean(0))/(Xb.std(0)+1e-9)
    m0 = LogisticRegression(max_iter=1000, solver="lbfgs").fit(Xb,y)
    p0 = m0.predict_proba(Xb)[:,1]
    if feature is None:
        return y,p0,p0
    X = np.column_stack([Xb, np.array([r[feature] for r in sub],float)])
    X = (X-X.mean(0))/(X.std(0)+1e-9)
    m1 = LogisticRegression(max_iter=1000, solver="lbfgs").fit(X,y)
    p1 = m1.predict_proba(X)[:,1]
    return y,p0,p1

def make_subs(label_col):
    out={}
    for tag,lbls in [("paper",("R","NR")),("s13",("R","NR"))]:
        sub=[dict(r,_y=(1 if r[label_col]=="R" else 0)) for r in recs if r[label_col] in lbls]
        out[tag]=sub
    return out

COHORTS=[("paper_SD_excluded_MAIN","label_paper"),("s13_6_SD_into_NR_SENSITIVITY","label_s13_6")]

# 5) 点估计
results=[]
for cname,lcol in COHORTS:
    subs=make_subs(lcol)
    sub=subs["paper" if cname.startswith("paper") else "s13"]
    y,p0,_=fit_predict(sub,None)
    res={"cohort":cname,"n":len(sub),"n_R":int(y.sum()),"n_NR":int((y==0).sum()),
         "auc_base":round(roc_auc_score(y,p0),3)}
    for name in ranks:
        _,_,p1=fit_predict(sub,"score_"+name)
        nri,idi,up,dn=nri_idi(y,p0,p1)
        res["auc_"+name]=round(roc_auc_score(y,p1),3)
        res["nri_"+name]=round(nri,3); res["idi_"+name]=round(idi,4)
        res["nri_up_"+name]=up; res["nri_down_"+name]=dn
    results.append(res)

point_meta={"layer":"taxonomy (CLR abundance PC1 at family/genus/species/strain)",
            "ranks":list(ranks),"baseline":"ALB+LDH+NLR",
            "n_lanes":len(lanes),"results":results,
            "scope":"secondary/exploratory, taxonomy genetic potential, hypothesis-generating, R=26"}
with open(os.path.join(HERE,"tax_results.json"),"w") as f:
    json.dump(point_meta,f,indent=2,ensure_ascii=False)

# 6) 分层 bootstrap CI（复用 step4 逻辑：按 R/NR 分层，B=1000，seed=0，回验）
rng=np.random.default_rng(0)
B=1000
ci_results=[]
verify=[]
for cname,lcol in COHORTS:
    subs=make_subs(lcol)
    sub=subs["paper" if cname.startswith("paper") else "s13"]
    y0,p0_,_=fit_predict(sub,None)
    R=[r for r in sub if r["_y"]==1]; NR=[r for r in sub if r["_y"]==0]
    entry={"cohort":cname,"n":len(sub),"B":B,"seed":0,"stratified":True,"modules":{}}
    for name in ranks:
        # 点估计回验
        _,_,p1c=fit_predict(sub,"score_"+name)
        nri_c,idi_c,_,_=nri_idi(y0,p0_,p1c)
        verify.append({"cohort":cname,"rank":name,
                       "boot_point":{"nri":round(nri_c,3),"idi":round(idi_c,4)},
                       "exact_point":{"nri":round(next(r["nri_"+name] for r in results if r["cohort"]==cname),3)}})
        nris=[]; idis=[]; daucs=[]; ok=0
        for b in range(B):
            rs=[R[i] for i in rng.integers(0,len(R),len(R))]+[NR[i] for i in rng.integers(0,len(NR),len(NR))]
            try:
                y,p0,p1=fit_predict(rs,"score_"+name)
                if len(set(y))<2: continue
                nri,idi,_,_=nri_idi(y,p0,p1)
                dauc=roc_auc_score(y,p1)-roc_auc_score(y,p0)
                nris.append(nri); idis.append(idi); daucs.append(dauc); ok+=1
            except Exception:
                continue
        nris=np.array(nris); idis=np.array(idis); daucs=np.array(daucs)
        entry["modules"][name]={
            "point":{"auc":next(r["auc_"+name] for r in results if r["cohort"]==cname),
                     "nri":round(nri_c,3),"idi":round(idi_c,4)},
            "ci95":{"nri":[round(float(np.percentile(nris,2.5)),4),round(float(np.percentile(nris,97.5)),4)],
                    "idi":[round(float(np.percentile(idis,2.5)),4),round(float(np.percentile(idis,97.5)),4)],
                    "auc_delta":[round(float(np.percentile(daucs,2.5)),4),round(float(np.percentile(daucs,97.5)),4)]},
            "frac_nri_pos":round(float((nris>0).mean()),3),
            "n_boot_ok":ok,"n_boot_fail":B-ok}
    ci_results.append(entry)

all_match=all(abs(v["boot_point"][k]-v["exact_point"][k])<1e-9 for v in verify for k in ("nri",))
ci_meta={"layer":"taxonomy CLR-PC1","verify":verify,"all_match":all_match,
         "nri_idi_definition":"与 step3 同款: category-free by direction; IDI=mean|p_new-p_base|",
         "env":"numpy/scipy/sklearn 本机; LogisticRegression(max_iter=1000,solver=lbfgs); bootstrap B=1000 seed=0",
         "results":ci_results}
with open(os.path.join(HERE,"tax_bootstrap_ci.json"),"w") as f:
    json.dump(ci_meta,f,indent=2,ensure_ascii=False)

print("=== point ==="); print(json.dumps(point_meta,indent=2,ensure_ascii=False))
print("all_match:",all_match)
print("=== CI summary ===")
for r in ci_results:
    for name,m in r["modules"].items():
        print(f"  {r['cohort'][:10]} {name}: NRI {m['point']['nri']:+.3f} CI {m['ci95']['nri']} boot_ok={m['n_boot_ok']}")
