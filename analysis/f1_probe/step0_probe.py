#!/usr/bin/env python3
# ============================================================
# 线属声明（防混淆）：本脚本【混合】两条线，按输出文件名前缀区分——
#   gj_ / zh_  = P1 线（Gunjur / Zheng 标注），F1 对话框不要分析这些文件
#   pa_ / ds_  = F1 线（prior-art / DEER-GMPS 资源），P1 对话框不要分析这些文件
# F1 对话框接手时：只需补跑 pa_/ds_ 的未完成端点；gj_/zh_ 已落盘会 SKIP，无副作用。
# 详见 ../HANDOFF_F1_交接包.md §4
# ============================================================
"""Step-0 probe: P1 annotation closure (Gunjur/Zheng) + F1 prior-art + DEER/GMPS sizing.
Evidence discipline: curl subprocess with strict --max-time, raw response + SHA256,
resume (skip on-disk non-empty), parallel<=1 (sequential), no interpretation of timeout as absence.
"""
import os, hashlib, time, subprocess
from urllib.parse import quote

BASE = os.path.dirname(os.path.abspath(__file__))
RAW = os.path.join(BASE, "raw")
os.makedirs(RAW, exist_ok=True)
UA = "WB-step0-probe/1.0 (mailto:research@workbuddy.local)"

def epmc(q, pagesize=25):
    return ("https://www.ebi.ac.uk/europepmc/webservices/rest/search?query="
            + quote(q) + "&format=json&pageSize=%d&resultType=core" % pagesize)

TARGETS = [
    # ---------- P1 line A: Gunjur annotation closure ----------
    ("gj_MOESM3_springer.xlsx",
     "https://static-content.springer.com/esm/art%3A10.1038%2Fs41591-024-02823-z/MediaObjects/41591_2024_2823_MOESM3_ESM.xlsx"),
    ("gj_MOESM3_epmcbin.xlsx",
     "https://www.ebi.ac.uk/europepmc/articles/PMC10957475/bin/41591_2024_2823_MOESM3_ESM.xlsx"),
    ("gj_supp_all.zip",
     "https://www.ebi.ac.uk/europepmc/webservices/rest/PMC10957475/supplementaryFiles"),
    ("gj_erp134027_run.tsv",
     "https://www.ebi.ac.uk/ena/portal/api/filereport?accession=ERP134027&result=read_run&fields=run_accession,sample_accession,sample_alias,sample_title,library_source,library_strategy,read_count,base_count&format=tsv&limit=0"),
    # ---------- P1 line B: Zheng W27 cross-check ----------
    # (Table S3 + ENA run table already on disk under raw/ and p0_probe/raw/)
    ("zh_fulltext_again.xml",
     "https://www.ebi.ac.uk/europepmc/webservices/rest/PMC6651993/fullTextXML"),
    # ---------- F1 line C: prior-art hard check ----------
    ("pa_posctrl.json", epmc("DOI:10.1186/s13073-019-0672-4")),
    ("pa_paired_ici.json", epmc('("metatranscriptome" OR "metatranscriptomic") AND ("immunotherapy" OR "immune checkpoint" OR "PD-1")', 40)),
    ("pa_hmm_gap.json", epmc('("bile acid" OR "sulfotransferase" OR "steroid" OR "sulfonation") AND ("metatranscriptome" OR "metatranscriptomic")', 40)),
    ("pa_gap_predict.json", epmc('("metagenome" AND "metatranscriptome") AND ("responder" OR "response") AND ("gene family" OR "functional gene")', 40)),
    ("pa_same_team.json", epmc('AUTH:"Peters BA" AND (metatranscriptome OR microbiome OR melanoma)', 30)),
    ("pa_same_cohort.json", epmc('("melanoma") AND ("metatranscriptome") AND ("gut microbiome")', 40)),
    ("pa_peters_citations.json",
     "https://www.ebi.ac.uk/europepmc/webservices/rest/PMC6785875/citations?format=json&pageSize=100"),
    # ---------- F1 line D: DEER/GMPS resource sizing ----------
    ("ds_hf_deer_dataset_tree.json",
     "https://huggingface.co/api/datasets/cuhkaih/deer/tree/main?recursive=true"),
    ("ds_hf_deer_model_tree.json",
     "https://huggingface.co/api/models/cuhkaih/deer/tree/main?recursive=true"),
    ("ds_gmps_api_species.json", "https://gmpsdb.cn/api/species"),
    ("ds_gmps_api_download.json", "https://gmpsdb.cn/api/download"),
]

def fetch(name, url, tries=3, timeout=25):
    p = os.path.join(RAW, name)
    if os.path.exists(p) and os.path.getsize(p) > 0 and not os.path.exists(p + ".FAILED"):
        print("SKIP   %-32s (on disk, %d B)" % (name, os.path.getsize(p)), flush=True)
        return "skip"
    last = ""
    for i in range(tries):
        try:
            r = subprocess.run(
                ["curl", "-s", "-L", "--max-time", str(timeout), "-A", UA,
                 "-o", p, "-w", "%{http_code}",
                 url], capture_output=True, text=True, timeout=timeout + 6)
            code = r.stdout.strip()
            size = os.path.getsize(p) if os.path.exists(p) else 0
            if code == "200" and size > 0:
                sha = hashlib.sha256(open(p, "rb").read()).hexdigest()
                open(p + ".sha256", "w").write(sha + "  " + name + "\n")
                if os.path.exists(p + ".FAILED"):
                    os.remove(p + ".FAILED")
                print("OK     %-32s http=200 bytes=%d sha=%s" % (name, size, sha[:12]), flush=True)
                return "ok"
            last = "http=%s bytes=%d" % (code, size)
            if os.path.exists(p) and size == 0:
                os.remove(p)
        except Exception as e:
            last = repr(e)[:120]
        print("RETRY  %-32s #%d %s" % (name, i + 1, last), flush=True)
        time.sleep(2)
    open(p + ".FAILED", "w").write(url + "\n" + last + "\n")
    print("FAILED %-32s %s" % (name, last), flush=True)
    return "failed"

if __name__ == "__main__":
    print("=== Step-0 probe start: %d targets ===" % len(TARGETS), flush=True)
    ok = fail = skip = 0
    for name, url in TARGETS:
        s = fetch(name, url)
        ok += (s == "ok"); fail += (s == "failed"); skip += (s == "skip")
    print("=== DONE ok=%d failed=%d skipped=%d ===" % (ok, fail, skip), flush=True)
