#!/usr/bin/env python3
"""
§13.6 次要分析准备：从 Gunjur(MOESM3) + 标注闭环结果 提取建模元数据表。
纯本机零成本、nice -n 15 运行；不碰云、不碰 HMM 矩阵、不跑模型。

输出：
  gunjur_modeling_table.tsv   —— 每行一个 run（患者级标签 + 临床基线 + 混杂）
  gunjur_modeling_table.json  —— 口径分布、缺失率、关联核查、输入 SHA256

两套 BOR 二分类口径并列落盘，不擅自定夺：
  paper 口径：R=CR+PR / NR=PD+cPD / SD=NA(论文排除)。取 R_vs_PD 现成列。
  s13.6 口径：R=CR+PR / NR=SD+PD+cPD（§13.6.3 写 NR=SD+PD，cPD 按 P0 并入 PD）。
"""
import json, hashlib, csv, os
import openpyxl

BASE = os.path.dirname(os.path.abspath(__file__))
XLSX = os.path.join(BASE, "..", "f1_probe", "raw", "gj_MOESM3_springer.xlsx")
CLOSURE = os.path.join(BASE, "annotation_closure_result.json")


def sha256(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def sheet_rows(wb, name):
    ws = wb[name]
    it = ws.iter_rows(values_only=True)
    hdr = list(next(it))
    return [dict(zip(hdr, r)) for r in it if any(x is not None for x in r)]


wb = openpyxl.load_workbook(XLSX, read_only=True, data_only=True)
pm = sheet_rows(wb, "patient_metadata")            # lane_id + BOR + 临床
ma = sheet_rows(wb, "metadata_and_clr_abundances")  # lane_id + R_vs_PD(论文现成) + PFS12
rq = sheet_rows(wb, "reads_qc")                     # lane_id + sample_id
ma_by_lane = {r["lane_id"]: r for r in ma}
rq_by_lane = {r["lane_id"]: r for r in rq}

closure = json.load(open(CLOSURE))
smap = closure["gunjur"]["sample_mapping"]           # 106 条
smap_by_lane = {r["lane_id"]: r for r in smap}


def paper_label(bor, rv):
    if rv == "True":
        return "R"
    if rv == "False":
        return "NR"     # PD + cPD
    if rv == "NA":
        return "NA"     # SD 论文排除
    if bor in ("CR", "PR"):
        return "R"
    if bor in ("PD", "cPD"):
        return "NR"
    return "NA"


def s13_label(bor):
    if bor in ("CR", "PR"):
        return "R"
    if bor in ("SD", "PD", "cPD"):
        return "NR"
    return "NA"


out = []
for r in pm:
    lane = r["lane_id"]
    s = smap_by_lane.get(lane, {})
    q = rq_by_lane.get(lane, {})
    m = ma_by_lane.get(lane, {})
    bor = r["BOR"]
    rv = m.get("R_vs_PD")
    runs = s.get("run_accession") or []
    out.append({
        "run_accession": ";".join(runs) if isinstance(runs, list) else str(runs),
        "sample_id": s.get("sample_id") or q.get("sample_id") or "",
        "lane_id": lane,
        "BOR": bor,
        "paper_R_vs_PD": rv,
        "label_paper": paper_label(bor, rv),
        "label_s13_6": s13_label(bor),
        "ALB": r.get("ALB"), "LDH": r.get("LDH"), "NLR": r.get("NLR"), "PLAT": r.get("PLAT"),
        "ECOG": r.get("ECOG_baseline"), "BMI": r.get("BMI"), "age": r.get("age"), "sex": r.get("sex"),
        "antibiotic_use": r.get("antibiotic_use"), "PPI_use": r.get("PPI_use"), "chemo_use": r.get("chemo_use"),
        "histology": r.get("histology_cohort"), "site": r.get("site"),
        "PFS": r.get("PFS"), "OS": r.get("OS"), "PFS12": m.get("PFS12"),
    })

cols = list(out[0].keys())
tsv = os.path.join(BASE, "gunjur_modeling_table.tsv")
with open(tsv, "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=cols, delimiter="\t")
    w.writeheader()
    w.writerows(out)

dist = lambda k: {v: sum(1 for x in out if str(x[k]) == v) for v in sorted(set(str(x[k]) for x in out))}
res = {
    "generated": "2026-12-10",
    "purpose": "§13.6 次要分析准备：Gunjur 建模元数据（非 HMM 矩阵、非模型结果）",
    "n_rows": len(out),
    "linkage": {
        "patient_metadata": len(pm),
        "linked_meta_clr": sum(1 for r in pm if r["lane_id"] in ma_by_lane),
        "linked_reads_qc": sum(1 for r in pm if r["lane_id"] in rq_by_lane),
        "linked_closure_map": sum(1 for r in pm if r["lane_id"] in smap_by_lane),
        "run_accession_nonempty": sum(1 for x in out if x["run_accession"] not in ("", "None", "[]")),
    },
    "BOR_dist": dist("BOR"),
    "label_paper_dist": dist("label_paper"),
    "label_s13_6_dist": dist("label_s13_6"),
    "missing_clinical": {c: sum(1 for x in out if x[c] in (None, "", "NA")) for c in
                         ("ALB", "LDH", "NLR", "PLAT", "ECOG", "antibiotic_use", "PPI_use", "chemo_use", "histology")},
    "input_sha256": {os.path.basename(XLSX): sha256(XLSX), os.path.basename(CLOSURE): sha256(CLOSURE)},
    "note": "两套二分类口径并列、未定主口径；SD 在 paper 口径被排除(NA)、在 §13.6 口径并入 NR；未跑任何 HMM/模型/NRI-IDI",
}
json.dump(res, open(os.path.join(BASE, "gunjur_modeling_table.json"), "w"), ensure_ascii=False, indent=2)
print(json.dumps(res, ensure_ascii=False, indent=2))
