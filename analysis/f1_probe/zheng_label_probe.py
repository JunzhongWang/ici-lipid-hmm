#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Zheng label availability probe + F1 T1-T4.
STAGE: metadata / API / small-file ONLY. NO large reads downloaded. NO model inference.

Zheng part: determine whether the per-dataset R/NR response mapping for PRJNA505228
  (Zheng 2019, JITC, doi 10.1186/s40425-019-0650-9, PMC6651993) is publicly retrievable.
  - ENA sample attributes (patient/timepoint alias; is R/NR present?)
  - EPMC supplementaryFiles package (is Table S3 public? contains R/NR?)
  - BMC article page supplementary links
  - patient-ID reconstruction from run-table aliases

F1 T1: paired DNA/RNA run tables for PRJNA354235 / PRJEB62473 / PRJNA389280;
       library_source + sample aliases to find host_subject_id/timepoint pairing.
F1 T2: ICI/oncology paired DNA/RNA cohort search (with positive control).
F1 T3: DEER example + CPU env availability (HEAD + small manifests only; NO 401MB download).
F1 T4: GMPS download interface + Zenodo 17456214 metadata.

Discipline: every response saved + SHA256; SKIP-if-exists (resumable);
            verified/mismatch/not_found; never treat timeout as "not public".
CPU: network-I/O only, single-thread, run under `nice -n 15`.
"""
import os, sys, json, hashlib, time, subprocess, urllib.parse

BASE = "/Users/junzhongwang/WorkBuddy/2026-12-01-16-05-55/output/2026-12-08-ici-lipidHMM/f1_probe"
RAW = os.path.join(BASE, "raw")
os.makedirs(RAW, exist_ok=True)

UA = {"User-Agent": "WB-F1-probe/1.0 (mailto:research@workbuddy.local)"}
ENA = "https://www.ebi.ac.uk/ena/portal/api/"
EBROWSER = "https://www.ebi.ac.uk/ena/browser/api/"
EPMC = "https://www.ebi.ac.uk/europepmc/webservices/rest/"

RUN_FIELDS = ",".join([
    "run_accession", "sample_accession", "sample_title", "sample_alias",
    "study_accession", "secondary_study_accession", "read_count", "base_count",
    "library_layout", "library_strategy", "library_source", "scientific_name",
])

def filereport(acc, result="read_run", fields=RUN_FIELDS):
    return (ENA + "filereport?accession=%s&result=%s&fields=%s&format=tsv&limit=0"
            % (acc, result, fields))

ENDPOINTS = [
    # ---------- ZHENG label availability ----------
    # EPMC supplementary package (contains Additional file 8 = Table S3 QC; does it carry R/NR?)
    # NOTE: use supplemental-file LIST via fullTextXML <supplementary-material> xrefs already on disk;
    # the raw supplementaryFiles endpoint can return a large zip, so probe with HEAD-style small GET only.
    ("zheng_epmc_supp.html", "https://europepmc.org/articles/PMC6651993/supplementaryFiles"),
    # ENA sample result table (all 50 samples; alias = patient-timepoint)
    ("zheng_ena_sample.tsv", filereport("PRJNA505228", result="sample",
        fields="sample_accession,sample_alias,sample_title,host,collection_date,host_body_site")),
    # BMC/JITC article page (supplementary file links & visibility)
    ("zheng_bmc_article.html", "https://jitc.biomedcentral.com/articles/10.1186/s40425-019-0650-9"),
    # PMC OA service metadata (is there a supplementary bundle?)
    ("zheng_ncbi_oa.fcgi", "https://www.ncbi.nlm.nih.gov/pmc/utils/oa/oa.fcgi?id=PMC6651993"),
    # ---------- F1 T1: paired DNA/RNA cohorts ----------
    ("t1_run_PRJNA354235.tsv", filereport("PRJNA354235")),
    ("t1_run_PRJEB62473.tsv", filereport("PRJEB62473")),
    ("t1_run_PRJNA389280.tsv", filereport("PRJNA389280")),
    # sample result tables (subject/timepoint attrs live here)
    ("t1_sample_PRJNA354235.tsv", filereport("PRJNA354235", result="sample",
        fields="sample_accession,sample_alias,sample_title,host,collection_date,host_body_site")),
    ("t1_sample_PRJEB62473.tsv", filereport("PRJEB62473", result="sample",
        fields="sample_accession,sample_alias,sample_title,host,collection_date,host_body_site")),
    ("t1_sample_PRJNA389280.tsv", filereport("PRJNA389280", result="sample",
        fields="sample_accession,sample_alias,sample_title,host,collection_date,host_body_site")),
    # positive control: a known-paired sample XML (PRJNA354235) to inspect SAMPLE_ATTRIBUTES
    ("t1_sample_xml_PROBE.xml", EBROWSER + "xml/SAMEA3972782"),
    # ---------- F1 T2: ICI/oncology paired DNA/RNA search ----------
    ("t2_epmc_ici_rna.json", EPMC + "search?query="
        + urllib.parse.quote('("metatranscriptom*" AND ("immunotherapy" OR "immune checkpoint" OR "anti-PD-1") AND ("paired" OR "matched" OR "longitudinal"))', safe="")
        + "&format=json&pageSize=25&resultType=core"),
    ("t2_epmc_tumor_rna.json", EPMC + "search?query="
        + urllib.parse.quote('("metatranscriptom*" AND ("tumor" OR "cancer" OR "neoplasm") AND "gut microbiome")', safe="")
        + "&format=json&pageSize=25&resultType=core"),
    # positive control: known-paired cohort MUST be recalled (PRJNA354235 / iHMP)
    ("t2_epmc_posctrl.json", EPMC + "search?query="
        + urllib.parse.quote('PRJNA354235', safe="")
        + "&format=json&pageSize=5&resultType=core"),
    ("t2_ena_ici_rna.tsv", ENA + "search?result=read_study&query="
        + urllib.parse.quote('study_title="*immunotherapy*" AND library_source="*TRANSCRIPTOMIC*"', safe="")
        + "&fields=study_accession,secondary_study_accession,study_title&format=tsv&limit=0"),
    # ---------- F1 T3: DEER availability (HEAD/manifests only, NO 401MB) ----------
    ("t3_deer_repo.json", "https://api.github.com/repos/WangJiuming/deer"),
    ("t3_deer_contents.json", "https://api.github.com/repos/WangJiuming/deer/contents"),
    ("t3_deer_env_cpu.yml", "https://raw.githubusercontent.com/WangJiuming/deer/main/env/env_cpu.yml"),
    ("t3_deer_readme.md", "https://raw.githubusercontent.com/WangJiuming/deer/main/README.md"),
    ("t3_hf_deer.json", "https://huggingface.co/api/models/cuhkaih/deer"),
    # ---------- F1 T4: GMPS ----------
    ("t4_zenodo_17456214.json", "https://zenodo.org/api/records/17456214"),
    ("t4_gmps_home.html", "https://gmpsdb.cn/"),
]

STATUS = []

def fetch(name, url, tries=2, timeout=25):
    """curl-based GET via system proxy; strict --max-time avoids the urllib hang."""
    p = os.path.join(RAW, name)
    if os.path.exists(p) and os.path.getsize(p) > 0:
        print("SKIP   %-32s (on disk)" % name, flush=True)
        STATUS.append((name, "skip", os.path.getsize(p), ""))
        return "skip"
    last = ""
    for i in range(tries):
        try:
            r = subprocess.run(
                ["curl", "-s", "-L", "--max-time", str(timeout + 5),
                 "--connect-timeout", "10", "-A", UA["User-Agent"],
                 "-w", "\n__HTTP__%{http_code}", url],
                capture_output=True, timeout=timeout + 10)
            raw = r.stdout
            if b"\n__HTTP__" not in raw:
                raise ValueError("no http marker; stderr=" + r.stderr[:120].decode("utf-8", "ignore"))
            body, code = raw.rsplit(b"\n__HTTP__", 1)
            code = code.decode().strip()
            if not body:
                raise ValueError("empty body http=" + code)
            if code.startswith(("4", "5")):
                raise ValueError("http=" + code)
            with open(p, "wb") as f:
                f.write(body)
            sha = hashlib.sha256(body).hexdigest()
            with open(p + ".sha256", "w") as f:
                f.write(sha + "  " + name + "\n")
            print("OK     %-32s http=%s bytes=%d sha=%s" % (name, code, len(body), sha[:12]), flush=True)
            STATUS.append((name, "ok", len(body), sha))
            return "ok"
        except Exception as e:
            last = repr(e)[:150]
            print("RETRY  %-32s #%d %s" % (name, i + 1, last), flush=True)
            time.sleep(1)
    with open(p + ".FAILED", "w") as f:
        f.write(url + "\n" + last + "\n")
    print("FAILED %-32s %s" % (name, last), flush=True)
    STATUS.append((name, "failed", 0, ""))
    return "failed"

def main():
    print("=== fetch stage (single-thread, nice -n 15) ===", flush=True)
    for name, url in ENDPOINTS:
        fetch(name, url)

    out = {
        "probe": "Zheng label + F1 T1-T4 metadata probe",
        "date": time.strftime("%Y-%m-%d %H:%M:%S"),
        "discipline": "metadata/API/small-manifest only; NO reads; NO inference; raw+SHA256 in raw/",
        "fetch_status": [{"name": n, "status": s, "bytes": b, "sha256": h} for n, s, b, h in STATUS],
    }
    with open(os.path.join(BASE, "zheng_f1_fetch_status.json"), "w", encoding="utf-8") as f:
        json.dump(out, f, ensure_ascii=False, indent=2)
    print("\nWROTE zheng_f1_fetch_status.json", flush=True)

if __name__ == "__main__":
    main()
