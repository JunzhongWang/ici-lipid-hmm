#!/usr/bin/env python3
"""K1 step1: 854万项目蛋白 DIAMOND blastp vs uhgp90 -> 最佳命中UHGG ID (分片断点续跑).

蛋白头 = genome__contig__j. 输出 f6: qseqid sseqid pident length ... evalue bitscore.
按 N 蛋白分片, 每片输出 ko_diamond/chunk_XXX.tsv; 已存在且非空即跳过 (断点续跑).
阈值: --fast -k 1 -e 1e-5 (与路线B一致; --very-sensitive实测10万蛋白>6min外推60+h不可行, 2026-12-17止损).
"""
import os, subprocess, time, sys

BASE = "/data/gunjur_A"
DB = "/data/ref/uhgp90.dmnd"
FAA = f"{BASE}/all_proteins.faa"
OUTDIR = f"{BASE}/ko_diamond"
CHUNK = int(sys.argv[1]) if len(sys.argv) > 1 else 200000
os.makedirs(OUTDIR, exist_ok=True)

# 分片读蛋白 (记录边界), 每片写临时 faa + 跑 diamond
prots = []          # (header_line, seq_lines...)
cur_h = None
cur_seq = []
chunks = []
nprot = 0

def flush_chunk():
    global cur_h, cur_seq
    if cur_h is not None:
        prots.append((cur_h, cur_seq))
        cur_h, cur_seq = None, []

t0 = time.time()
with open(FAA) as fh:
    for line in fh:
        if line.startswith(">"):
            if cur_h is not None:
                prots.append((cur_h, cur_seq))
                if len(prots) >= CHUNK:
                    chunks.append(prots); prots = []
            cur_h, cur_seq = line, []
        else:
            cur_seq.append(line)
if cur_h is not None:
    prots.append((cur_h, cur_seq))
if prots:
    chunks.append(prots)
print(f"TOTAL_PROTEINS={sum(len(c) for c in chunks)} CHUNKS={len(chunks)} CHUNK={CHUNK}", flush=True)

total_hits = 0
for ci, chunk in enumerate(chunks):
    faa = f"{OUTDIR}/chunk_{ci:03d}.faa"
    tsv = f"{OUTDIR}/chunk_{ci:03d}.tsv"
    if os.path.exists(tsv) and os.path.getsize(tsv) > 0:
        nh = sum(1 for _ in open(tsv))
        total_hits += nh
        print(f"[{ci+1}/{len(chunks)}] SKIP chunk_{ci:03d} hits={nh}", flush=True)
        continue
    with open(faa, "w") as o:
        for h, s in chunk:
            o.write(h)
            o.writelines(s)
    cmd = ["nice", "-n", "15", "diamond", "blastp", "-d", DB, "-q", faa,
           "-o", tsv, "-f", "6", "--fast", "-k", "1", "-e", "1e-5", "--threads", "16"]
    ts = time.time()
    r = subprocess.run(cmd, stdout=subprocess.DEVNULL, stderr=subprocess.PIPE, text=True)
    nh = sum(1 for _ in open(tsv)) if os.path.exists(tsv) else 0
    total_hits += nh
    print(f"[{ci+1}/{len(chunks)}] chunk_{ci:03d} prots={len(chunk)} hits={nh} "
          f"{time.time()-ts:.0f}s rc={r.returncode}", flush=True)
    if r.returncode != 0:
        print("STDERR:", r.stderr[-500:], flush=True)
    # 跑完即删临时 faa 省磁盘
    if os.path.exists(tsv) and os.path.getsize(tsv) > 0 and r.returncode == 0:
        os.remove(faa)

print(f"DIAMOND_ALL_DONE total_hits={total_hits} elapsed={time.time()-t0:.0f}s", flush=True)
