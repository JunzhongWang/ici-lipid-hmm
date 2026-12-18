#!/usr/bin/env python3
"""路线B: 从 gunjur_modeling_table.tsv 生成逐样本处理 manifest 与 run->lane 映射.
- manifest.tsv: run_accession 单列(带表头), 供 pipelineB_per_sample.sh 逐行读取.
- run_lane_label.tsv: run_accession / lane_id / label_paper / label_s13_6 / ALB / LDH / NLR,
  供 stepB_model.py 把 reads-derived family 矩阵关联到临床建模表.
纯本机零成本、不联网、不改任何已有产物.
"""
import csv, os, hashlib

HERE = os.path.dirname(os.path.abspath(__file__))
SRC = os.path.join(HERE, "..", "gunjur_modeling_table.tsv")

def sha256(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()

with open(SRC) as f:
    rows = list(csv.DictReader(f, delimiter="\t"))

manifest = os.path.join(HERE, "manifest.tsv")
with open(manifest, "w") as f:
    f.write("run_accession\n")
    for r in rows:
        run = r["run_accession"].split(";")[0].strip()
        if run and run != "None":
            f.write(run + "\n")

keep = ["run_accession", "lane_id", "BOR", "label_paper", "label_s13_6", "ALB", "LDH", "NLR"]
rl = os.path.join(HERE, "run_lane_label.tsv")
with open(rl, "w") as f:
    w = csv.DictWriter(f, fieldnames=keep, delimiter="\t", extrasaction="ignore")
    w.writeheader()
    for r in rows:
        run = r["run_accession"].split(";")[0].strip()
        if run and run != "None":
            w.writerow(r)

print("rows_in=%d manifest=%d map=%d src_sha256=%s" % (
    len(rows), sum(1 for _ in open(manifest)) - 1, sum(1 for _ in open(rl)) - 1, sha256(SRC)))
