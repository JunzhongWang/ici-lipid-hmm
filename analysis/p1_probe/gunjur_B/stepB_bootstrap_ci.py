#!/usr/bin/env python3
"""路线B bootstrap CI: 给 stepB 的 NRI/IDI/AUC 加 95% CI (P0).

设计原则（两路对称）:
- recs 重建管线、模块评分、nri_idi、LogisticRegression 设定: 逐字复用 stepB_model.py
  (reads-derived family CPM; LogisticRegression(max_iter=1000) 默认设定) —— 保证 CI 与
  stepB 点估计同源, 而不是与路线A同源。
- 分层 bootstrap 框架 (按 R/NR 分层, B=1000, seed=0, percentile CI, 回验 ABORT):
  复用路线A step4_bootstrap_ci.py, 但回验基准换成 stepB_results.json。
- 先回验: 全样本点估计须与 stepB_results.json 一致, 否则写 abort 并 SystemExit(2)。
- 不改 stepB_model.py / stepB_results.json。

scope: secondary/exploratory, reads-detection only, hypothesis-generating; R=26, CI 宽, 不夸大。
输出: /data/gunjur_B/stepB_bootstrap_ci.json
"""
import os, csv, json, glob, numpy as np
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score

BASE = "/data/gunjur_B"
B = 1000
SEED = 0
rng = np.random.default_rng(SEED)


def load_tsv(p):
    with open(p) as f:
        r = csv.reader(f, delimiter="\t")
        h = next(r)
        return h, [dict(zip(h, row)) for row in r]


# ===== 1-5) 与 stepB_model.py 完全相同的 recs 重建管线 =====
_, map_rows = load_tsv(f"{BASE}/run_lane_label.tsv")
run2meta = {r["run_accession"]: r for r in map_rows}
print(f"run->label map: {len(run2meta)} runs", flush=True)

all_fams = set()
raw = {}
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

sample_family = {}
for run, fam2c in raw.items():
    tot = sum(fam2c.values())
    vec = np.array([fam2c.get(f, 0.0) for f in fams], dtype=float)
    sample_family[run] = vec / tot * 1e6 if tot > 0 else vec

fam_set = set(fams)
A_fams = [f for f in fams if f.startswith("Bai") or f.startswith("BSH") or "hsdh" in f.lower()]
B1_fams = [f for f in fams if f in ("cysC", "cysD", "BtSULT")]
B2_fams = [f for f in fams if f.lower() in ("kstd", "ksha", "hsa", "cyp125", "chod", "cypc") or f.lower().startswith("hsa")]
print(f"module families: A={len(A_fams)} B1={len(B1_fams)} B2={len(B2_fams)}", flush=True)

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
print(f"modeling records rebuilt: {len(recs)}", flush=True)


# ===== stepB 同款统计函数（逐字复用, 保证与点估计同源）=====
def nri_idi(y, p_base, p_new, cutoff=0.20):
    # 注: cutoff 在 stepB 中定义但未使用（category-free NRI by direction）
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
    # 与 stepB_model.py 完全一致: LogisticRegression(max_iter=1000) 默认设定
    m0 = LogisticRegression(max_iter=1000).fit(X_base, y)
    p0 = m0.predict_proba(X_base)[:, 1]
    auc0 = roc_auc_score(y, p0)
    if mod is None:
        return auc0, None, None, None
    X = np.column_stack([X_base, np.array([r[f"ESLP_{mod}"] for r in sub])])
    X = (X - X.mean(0)) / (X.std(0) + 1e-9)
    m1 = LogisticRegression(max_iter=1000).fit(X, y)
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


# ===== 回验: bootstrap 脚本点估计 vs stepB_results.json（不通过则 ABORT）=====
sB = json.load(open(f"{BASE}/stepB_results.json"))
sB_by_cohort = {r["cohort"]: r for r in sB["results"]}
verify = []
for label_col, cohort_name in [("label_paper", "paper_SD_excluded_MAIN"),
                                ("label_s13_6", "s13_6_SD_into_NR_SENSITIVITY")]:
    sub = get_sub(label_col)
    a0, _, _, _ = fit_predict(sub, None)
    ref = sB_by_cohort[cohort_name]
    ok = abs(round(a0, 3) - ref["auc_base"]) <= 0.001
    verify.append({"cohort": cohort_name, "boot_auc_base": round(a0, 3),
                   "stepB_auc_base": ref["auc_base"], "match": bool(ok)})
    for mod in ["A", "B1", "B2"]:
        _, a1, nri, idi = fit_predict(sub, mod)
        m_auc = abs(round(a1, 3) - ref[f"auc_{mod}"]) <= 0.001
        m_nri = abs(round(nri, 3) - ref[f"nri_{mod}"]) <= 0.001
        m_idi = abs(round(idi, 4) - ref[f"idi_{mod}"]) <= 0.0001
        ok = ok and m_auc and m_nri and m_idi
        verify.append({"cohort": cohort_name, "module": mod,
                       "boot": {"auc": round(a1, 3), "nri": round(nri, 3), "idi": round(idi, 4)},
                       "stepB": {"auc": ref[f"auc_{mod}"], "nri": ref[f"nri_{mod}"], "idi": ref[f"idi_{mod}"]},
                       "match": bool(m_auc and m_nri and m_idi)})
all_match = all(v["match"] for v in verify)
print(f"VERIFY all_match={all_match}", flush=True)
for v in verify:
    print(f"  {v}", flush=True)
if not all_match:
    print("VERIFY FAILED - ABORT (bootstrap 重建管线与 stepB 不一致, 不得采信)", flush=True)
    json.dump({"verify": verify, "all_match": False, "abort": True},
              open(f"{BASE}/stepB_bootstrap_ci.json", "w"), indent=2, ensure_ascii=False)
    raise SystemExit(2)


# ===== 分层 bootstrap（复用 step4 框架）=====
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
    "route": "B_reads_DIAMOND_115HMM bootstrap CI (P0, symmetric to routeA step4)",
    "verify": verify,
    "all_match": all_match,
    "nri_idi_definition": "stepB 同款: category-free NRI by direction (cutoff 定义未用); IDI=mean|p_new-p_base|",
    "scope": "secondary/exploratory, reads-detection only, hypothesis-generating; R=26, 不夸大, 不等同湿实验",
    "results": results,
}
with open(f"{BASE}/stepB_bootstrap_ci.json", "w") as j:
    json.dump(final, j, indent=2, ensure_ascii=False)
print(f"DONE all_match={all_match}", flush=True)
