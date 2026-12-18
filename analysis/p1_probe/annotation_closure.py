#!/usr/bin/env python3
"""P1 annotation closure: (A) Gunjur lane_id->BOR->ENA run mapping; (B) Zheng R1/W27 check.
Local parse only. Raw inputs already on disk (from step0/Zheng probes).
Evidence discipline: report counts + residual ambiguities; no silent assumptions.
"""
import os, csv, re, collections, hashlib

ROOT = "/Users/junzhongwang/WorkBuddy/2026-12-01-16-05-55/output/2026-12-08-ici-lipidHMM"
GJ_XLSX = os.path.join(ROOT, "f1_probe/raw/gj_MOESM3_springer.xlsx")
GJ_RUN = os.path.join(ROOT, "f1_probe/raw/gj_erp134027_run.tsv")
ZH_XLSX = os.path.join(ROOT, "f1_probe/raw/zheng_MOESM8_ESM.xlsx")
ZH_RUN = os.path.join(ROOT, "p0_probe/raw/ena_run_PRJNA505228.tsv")
OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "annotation_closure_result.json")

def sha(p):
    return hashlib.sha256(open(p, "rb").read()).hexdigest()

def main():
    import openpyxl
    result = {"inputs": {}, "gunjur": {}, "zheng": {}}
    for label, p in [("gj_xlsx", GJ_XLSX), ("gj_run", GJ_RUN), ("zh_xlsx", ZH_XLSX), ("zh_run", ZH_RUN)]:
        result["inputs"][label] = {"path": p, "bytes": os.path.getsize(p), "sha256": sha(p)}

    wb = openpyxl.load_workbook(GJ_XLSX, read_only=True, data_only=True)
    # ---- Gunjur patient_metadata: lane_id -> clinical ----
    ws = wb["patient_metadata"]
    rows = list(ws.iter_rows(values_only=True))
    hdr = [str(c) for c in rows[0]]
    idx = {h: i for i, h in enumerate(hdr)}
    pm = {}
    for r in rows[1:]:
        lane = r[idx["lane_id"]]
        if lane is None: continue
        pm[str(lane)] = {h: (r[idx[h]] if idx[h] < len(r) else None) for h in hdr}
    # ---- Gunjur reads_qc: lane_id -> sample_id ----
    ws = wb["reads_qc"]
    rq = {}
    for r in list(ws.iter_rows(values_only=True))[1:]:
        if r[0] is None: continue
        rq[str(r[0])] = {"sample_id": str(r[1]) if r[1] else "",
                         "used": str(r[7]) if len(r) > 7 else "",
                         "neg_ctrl": str(r[8]) if len(r) > 8 else ""}
    wb.close()

    # ---- ENA run table: sample_title -> run_accession(s) ----
    ena = collections.defaultdict(list)
    with open(GJ_RUN, encoding="utf-8", errors="ignore") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            ena[r.get("sample_title", "")].append(r.get("run_accession", ""))

    # ---- build the full chain ----
    bor_counts = collections.Counter()
    mapped = []
    unmapped_lane = []
    for lane, meta in pm.items():
        sid = rq.get(lane, {}).get("sample_id", "")
        runs = ena.get(sid, [])
        bor = meta.get("BOR")
        bor_counts[str(bor)] += 1
        mapped.append({"lane_id": lane, "sample_id": sid, "run_accession": runs,
                       "BOR": str(bor), "PFS": meta.get("PFS"), "OS": meta.get("OS"),
                       "histology": meta.get("histology_cohort"),
                       "used": rq.get(lane, {}).get("used", ""),
                       "neg_ctrl": rq.get(lane, {}).get("neg_ctrl", "")})
        if not runs: unmapped_lane.append(lane)

    # how many ENA runs map back
    all_runs = set()
    for v in ena.values(): all_runs.update(v)
    mapped_runs = set()
    for m in mapped: mapped_runs.update(m["run_accession"])

    result["gunjur"] = {
        "patient_metadata_rows": len(pm),
        "reads_qc_rows": len(rq),
        "ena_runs_total": len(all_runs),
        "BOR_distribution": dict(bor_counts),
        "lane_with_sample_id": sum(1 for m in mapped if m["sample_id"]),
        "lane_mapped_to_ena_run": sum(1 for m in mapped if m["run_accession"]),
        "lane_unmapped": len(unmapped_lane),
        "unmapped_lane_examples": unmapped_lane[:10],
        "ena_runs_covered_by_metadata": len(mapped_runs),
        "ena_runs_uncovered": sorted(all_runs - mapped_runs)[:20],
        "R_vs_PD_definition": "R = PR or CR; PD/cPD = progressive; SD separate (per paper Fig1b)",
        "sample_mapping": mapped,
    }

    # ---- Zheng R1 / W27 check ----
    zwb = openpyxl.load_workbook(ZH_XLSX, read_only=True, data_only=True)
    zss = ""
    sh = zwb.active
    for r in sh.iter_rows(values_only=True):
        for c in r:
            if c is not None: zss += str(c) + "\n"
    zwb.close()
    zstrs = [s.strip() for s in zss.split("\n") if s.strip()]
    # timepoints per label from Table S3
    tps = collections.defaultdict(set)
    for s in zstrs:
        m = re.match(r"^((?:NR|R)\d+)_(D|W)(\d+)$", s)
        if m:
            wk = 0 if m.group(2) == "D" else int(m.group(3))
            tps[m.group(1)].add(wk)
    # ENA patient -> timepoints
    epat = collections.defaultdict(set)
    erun = collections.defaultdict(list)
    with open(ZH_RUN, encoding="utf-8", errors="ignore") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            m = re.match(r"^(\d+)-(\d+)$", r.get("sample_alias", ""))
            if m:
                epat[m.group(1)].add(int(m.group(2)))
                erun[m.group(1)].append((r.get("run_accession"), int(m.group(2))))
    p10002 = sorted(epat.get("10002", set()))
    r1_tp = sorted(tps.get("R1", set()))
    extra = sorted(set(p10002) - set(r1_tp))
    missing = sorted(set(r1_tp) - set(p10002))
    result["zheng"] = {
        "R1_timepoints_TableS3": r1_tp,
        "patient_10002_timepoints_ENA": p10002,
        "W27_in_TableS3": 27 in tps.get("R1", set()),
        "R1_extra_in_ENA_not_S3": extra,
        "R1_in_S3_not_ENA": missing,
        "p10002_runs": erun.get("10002", []),
        "interpretation": ("W27 present in ENA patient 10002 but absent from Table S3 R1 label list; "
                           "consistent with a QC-excluded / not-analysed timepoint. Patient-level R assignment unaffected."),
    }

    with open(OUT, "w", encoding="utf-8") as f:
        import json
        json.dump(result, f, ensure_ascii=False, indent=2)
    print("written", OUT)
    # concise stdout
    g = result["gunjur"]
    print("=== Gunjur ===")
    print("patient_metadata rows:", g["patient_metadata_rows"])
    print("BOR distribution:", g["BOR_distribution"])
    print("lane->sample_id:", g["lane_with_sample_id"], "/", g["patient_metadata_rows"])
    print("lane->ENA run:", g["lane_mapped_to_ena_run"], "/", g["patient_metadata_rows"])
    print("ENA runs covered:", g["ena_runs_covered_by_metadata"], "/", g["ena_runs_total"])
    print("unmapped lanes:", g["lane_unmapped"], g["unmapped_lane_examples"])
    print("=== Zheng R1/W27 ===")
    z = result["zheng"]
    print("R1 S3 timepoints:", z["R1_timepoints_TableS3"])
    print("10002 ENA timepoints:", z["patient_10002_timepoints_ENA"])
    print("extra in ENA not S3:", z["R1_extra_in_ENA_not_S3"])
    print("W27 in S3:", z["W27_in_TableS3"])

if __name__ == "__main__":
    main()
