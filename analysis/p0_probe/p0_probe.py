#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
P0 data probe — STAGE: metadata / API ONLY. NO reads are downloaded.
Purpose (per 判定报告 §8/§9.4):
  1) run <-> sample <-> response-label mapping for PRJNA505228 / PRJEB61942 / CA209-538
  2) reachability of the actual FASTQ links (HEAD only, no body)
  3) sequencing-depth check (read_count / base_count / fastq_bytes) for HMM annotation suitability
  4) whether R1-style intermediates (gene catalog / abundance table / KO table) are exposed
  5) cloud status -> checked separately via read-only aws CLI (see report)
Discipline: every raw response saved + SHA256; SKIP-if-exists (resumable);
            verified / mismatch / not_found; never treat timeout as "not public".
CPU: network-I/O only. Run under `nice -n 15`, single-threaded.
"""
import os, sys, json, hashlib, time, urllib.request, urllib.parse, urllib.error

BASE = "/Users/junzhongwang/WorkBuddy/2026-12-01-16-05-55/output/2026-12-08-ici-lipidHMM/p0_probe"
RAW = os.path.join(BASE, "raw")
os.makedirs(RAW, exist_ok=True)

UA = {"User-Agent": "WB-P0-probe/1.0 (mailto:research@workbuddy.local)"}
ENA = "https://www.ebi.ac.uk/ena/portal/api/"
EPMC = "https://www.ebi.ac.uk/europepmc/webservices/rest/"
NCBI = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"

ENA_FIELDS = ",".join([
    "run_accession", "sample_accession", "sample_title", "sample_alias",
    "study_accession", "secondary_study_accession", "read_count", "base_count",
    "fastq_bytes", "fastq_ftp", "fastq_md5", "library_layout", "library_strategy",
    "library_source", "instrument_platform", "instrument_model", "scientific_name",
])

def ena_filereport(acc, result="read_run"):
    return (ENA + "filereport?accession=%s&result=%s&fields=%s&format=tsv&limit=0"
            % (acc, result, ENA_FIELDS))

ENDPOINTS = [
    # --- ENA read_run tables (the backbone of run/sample/depth mapping) ---
    ("ena_run_PRJEB61942.tsv", ena_filereport("PRJEB61942")),
    ("ena_run_ERP147020.tsv", ena_filereport("ERP147020")),
    ("ena_run_PRJNA505228.tsv", ena_filereport("PRJNA505228")),
    # --- ENA study-level XML (title / abstract / alias / center) ---
    ("ena_study_PRJEB61942.xml", "https://www.ebi.ac.uk/ena/browser/api/xml/PRJEB61942"),
    ("ena_study_PRJNA505228.xml", "https://www.ebi.ac.uk/ena/browser/api/xml/PRJNA505228"),
    # --- Europe PMC full text: Data availability + response-label source ---
    ("epmc_PMC11629153.xml", EPMC + "PMC11629153/fullTextXML"),
    ("epmc_PMC6651993.xml", EPMC + "PMC6651993/fullTextXML"),
    ("epmc_PMC10957475.xml", EPMC + "PMC10957475/fullTextXML"),
    # --- NCBI SRA esearch (cross-check run count for the SRA-native project) ---
    ("ncbi_esearch_PRJNA505228.json",
     NCBI + "esearch.fcgi?db=sra&term=PRJNA505228%5BAccession%5D&retmax=300&retmode=json"),
    # --- resolve CA209-538 (Gunjur 2024) accession; never guess it ---
    ("ena_search_CA209538.tsv",
     ENA + "search?result=read_study&query="
     + urllib.parse.quote('study_title="*CA209-538*"', safe="")
     + "&fields=study_accession,secondary_study_accession,study_title,study_alias&format=tsv&limit=0"),
    ("epmc_search_gunjur.json",
     EPMC + "search?query="
     + urllib.parse.quote('AUTH:"Gunjur" AND PUB_YEAR:2024', safe="")
     + "&format=json&pageSize=10&resultType=core"),
]

STATUS = []

def fetch(name, url, tries=2, timeout=25):
    p = os.path.join(RAW, name)
    if os.path.exists(p) and os.path.getsize(p) > 0:
        print("SKIP   %-34s (already on disk)" % name, flush=True)
        STATUS.append((name, "skip", os.path.getsize(p), ""))
        return "skip"
    last = ""
    for i in range(tries):
        try:
            req = urllib.request.Request(url, headers=UA)
            with urllib.request.urlopen(req, timeout=timeout) as r:
                data = r.read()
                code = r.status
            if not data:
                raise ValueError("empty body")
            with open(p, "wb") as f:
                f.write(data)
            sha = hashlib.sha256(data).hexdigest()
            with open(p + ".sha256", "w") as f:
                f.write(sha + "  " + name + "\n")
            print("OK     %-34s http=%s bytes=%d sha256=%s..." % (name, code, len(data), sha[:12]), flush=True)
            STATUS.append((name, "ok", len(data), sha))
            return "ok"
        except Exception as e:
            last = repr(e)[:180]
            print("RETRY  %-34s attempt=%d %s" % (name, i + 1, last), flush=True)
            time.sleep(2)
    with open(p + ".FAILED", "w") as f:
        f.write(url + "\n" + last + "\n")
    print("FAILED %-34s %s" % (name, last), flush=True)
    STATUS.append((name, "failed", 0, ""))
    return "failed"

def parse_run_tsv(name):
    """Return per-study aggregate from an ENA read_run TSV, or None."""
    p = os.path.join(RAW, name)
    if not (os.path.exists(p) and os.path.getsize(p) > 0):
        return None
    with open(p, encoding="utf-8", errors="ignore") as f:
        lines = [ln.rstrip("\n") for ln in f if ln.strip()]
    if not lines:
        return {"error": "empty"}
    hdr = lines[0].split("\t")
    idx = {h: i for i, h in enumerate(hdr)}
    def col(row, key):
        i = idx.get(key, -1)
        return row[i].strip() if (i >= 0 and i < len(row)) else ""
    rows = [ln.split("\t") for ln in lines[1:]]
    runs = [col(r, "run_accession") for r in rows if col(r, "run_accession")]
    samples = set(col(r, "sample_accession") for r in rows if col(r, "sample_accession"))
    titles = [col(r, "sample_title") for r in rows if col(r, "sample_title")]
    def to_int(s):
        try:
            return int(s)
        except Exception:
            return 0
    readcounts = [to_int(col(r, "read_count")) for r in rows]
    basecounts = [to_int(col(r, "base_count")) for r in rows]
    fqbytes = [to_int(col(r, "fastq_bytes").split(";")[0]) for r in rows]
    fqftps = [col(r, "fastq_ftp") for r in rows if col(r, "fastq_ftp")]
    layouts = sorted(set(col(r, "library_layout") for r in rows if col(r, "layout") or col(r, "library_layout")))
    instr = sorted(set(col(r, "instrument_platform") for r in rows if col(r, "instrument_platform")))
    srcs = sorted(set(col(r, "library_source") for r in rows if col(r, "library_source")))
    nonzero = [x for x in basecounts if x > 0]
    return {
        "header": hdr,
        "n_rows": len(rows),
        "n_runs": len(runs),
        "n_unique_samples": len(samples),
        "run_first": runs[:3],
        "run_last": runs[-3:],
        "sample_title_examples": titles[:5],
        "read_count_sum": sum(readcounts),
        "base_count_sum": sum(basecounts),
        "base_count_min": min(nonzero) if nonzero else None,
        "base_count_median": (sorted(nonzero)[len(nonzero) // 2] if nonzero else None),
        "base_count_max": max(basecounts) if basecounts else None,
        "fastq_bytes_sum_first_mate": sum(fqbytes),
        "n_rows_with_fastq_ftp": len(fqftps),
        "fastq_ftp_example": (fqftps[0].split(";")[0] if fqftps else ""),
        "library_layouts": layouts,
        "instrument_platforms": instr,
        "library_sources": srcs,
    }

def head_probe(url, timeout=20):
    """HTTP HEAD only — never reads the body. Proves link reachability, NOT full downloadability."""
    req = urllib.request.Request(url, headers=UA, method="HEAD")
    try:
        with urllib.request.urlopen(req, timeout=timeout) as r:
            return {"status": r.status,
                    "content_length": r.headers.get("Content-Length"),
                    "last_modified": r.headers.get("Last-Modified"),
                    "result": "reachable"}
    except urllib.error.HTTPError as e:
        return {"status": e.code, "result": "http_error"}
    except Exception as e:
        return {"status": None, "result": "error", "detail": repr(e)[:160]}

def main():
    print("=== P0 probe STAGE1: fetch metadata (single-thread, nice -n 15) ===", flush=True)
    for name, url in ENDPOINTS:
        fetch(name, url)

    print("\n=== P0 probe STAGE2: parse ENA read_run tables ===", flush=True)
    studies = {}
    for name, _ in ENDPOINTS:
        if name.startswith("ena_run_") and name.endswith(".tsv"):
            key = name[len("ena_run_"):-len(".tsv")]
            studies[key] = parse_run_tsv(name)
            s = studies[key]
            if s and "error" not in s:
                print("  %-14s rows=%d runs=%d samples=%d bases=%s fastq_bytes=%s ftp_rows=%d"
                      % (key, s["n_rows"], s["n_runs"], s["n_unique_samples"],
                         s["base_count_sum"], s["fastq_bytes_sum_first_mate"],
                         s["n_rows_with_fastq_ftp"]), flush=True)
            else:
                print("  %-14s -> %s" % (key, s), flush=True)

    print("\n=== P0 probe STAGE3: FASTQ link HEAD reachability (no body) ===", flush=True)
    reach = {}
    for key, s in studies.items():
        if not s or "error" in s or not s.get("fastq_ftp_example"):
            reach[key] = {"result": "no_fastq_link_in_tsv"}
            continue
        ftp = s["fastq_ftp_example"]
        if ftp.startswith("ftp://"):
            url = "https://" + ftp[len("ftp://"):]
        elif ftp.startswith("http"):
            url = ftp
        else:
            url = "https://" + ftp.lstrip("/")
        r = head_probe(url)
        r["url"] = url
        reach[key] = r
        print("  %-14s %s -> %s" % (key, url[:90], r.get("result")), flush=True)

    out = {
        "probe": "P0 metadata/reachability probe",
        "date": time.strftime("%Y-%m-%d %H:%M:%S"),
        "discipline": "metadata + HEAD only; NO reads downloaded; raw responses + SHA256 in raw/",
        "endpoints": [{"name": n, "url": u} for n, u in ENDPOINTS],
        "fetch_status": [{"name": n, "status": s, "bytes": b, "sha256": h} for n, s, b, h in STATUS],
        "ena_run_tables": studies,
        "fastq_head_reachability": reach,
    }
    with open(os.path.join(BASE, "p0_summary.json"), "w", encoding="utf-8") as f:
        json.dump(out, f, ensure_ascii=False, indent=2)
    print("\nWROTE p0_summary.json", flush=True)

if __name__ == "__main__":
    main()
