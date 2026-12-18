#!/usr/bin/env python3
"""路线A step2: 115 HMM 扫描合并蛋白库 -> genome x family 命中矩阵.
阈值纪律(复用hmm_annot_all.sh): 88用--cut_ga, 27用-E 1e-3; BaiE额外score>=50.
断点续跑: 每个HMM的domtbl非空(含0命中标记)即跳过.
输出: /data/gunjur_A/domtbl/<sub>/<base>.domtbl, /data/gunjur_A/genome_family.tsv
"""
import os, glob, subprocess, json, time

BASE = "/data/gunjur_A"
HMM = f"{BASE}/hmm115"
PRO = f"{BASE}/proteins"
DOM = f"{BASE}/domtbl"
os.makedirs(f"{DOM}/88", exist_ok=True)
os.makedirs(f"{DOM}/27", exist_ok=True)

# 1) 合并蛋白库 (蛋白头已含 genome__contig__j)
merged = f"{BASE}/all_proteins.faa"
if not (os.path.exists(merged) and os.path.getsize(merged) > 0):
    print(f"MERGE proteins start {time.strftime('%H:%M:%S')}", flush=True)
    n = 0
    with open(merged, "w") as o:
        for faa in sorted(glob.glob(f"{PRO}/*.faa")):
            with open(faa) as f:
                for line in f:
                    o.write(line)
                    if line.startswith(">"):
                        n += 1
    print(f"MERGE done: {n} proteins, {os.path.getsize(merged)/1e9:.2f}GB", flush=True)
else:
    n = sum(1 for _ in open(merged) if _.startswith(">")) if False else None
    print(f"MERGE SKIP: {os.path.getsize(merged)/1e9:.2f}GB", flush=True)

# 2) hmmsearch 逐HMM扫描 (断点续跑)
manifest = f"{HMM}/manifest.txt"
rows = []
with open(manifest) as f:
    for line in f:
        p = line.rstrip("\n").split("\t")
        if len(p) >= 2:
            rows.append((p[0], p[1]))
print(f"HMM scan: {len(rows)} HMMs", flush=True)
for i, (sub, fn) in enumerate(rows):
    base = fn[:-4] if fn.endswith(".hmm") else fn
    domtbl = f"{DOM}/{sub}/{base}.domtbl"
    if os.path.exists(domtbl):
        nh = sum(1 for L in open(domtbl) if L and not L.startswith("#"))
        print(f"  SKIP {sub}/{base} (hits={nh})", flush=True)
        continue
    hmm = f"{HMM}/{sub}/{fn}"
    cmd = ["hmmsearch", "--cpu", "2", "--domtblout", domtbl]
    if sub == "88":
        cmd.append("--cut_ga")
    else:
        cmd += ["-E", "1e-3"]
    cmd += [hmm, merged]
    t0 = time.time()
    r = subprocess.run(cmd, stdout=subprocess.DEVNULL, stderr=subprocess.PIPE)
    nh = sum(1 for L in open(domtbl) if L and not L.startswith("#")) if os.path.exists(domtbl) else -1
    print(f"  [{i+1}/{len(rows)}] {sub}/{base} hits={nh} {time.time()-t0:.0f}s rc={r.returncode}", flush=True)

# 3) 解析domtbl -> genome x family 二元携带矩阵
# domtblout列: target name=蛋白ID(genome__contig__j), query name=HMM名, score=full sequence score
fam_by_genome = {}   # genome -> set(family)
baiE_scores = {}     # genome -> max BaiE score
for sub in ["88", "27"]:
    for domtbl in sorted(glob.glob(f"{DOM}/{sub}/*.domtbl")):
        fam = os.path.basename(domtbl).replace(".domtbl", "")
        for line in open(domtbl):
            if not line or line.startswith("#"):
                continue
            p = line.split()
            if len(p) < 7:
                continue
            prot = p[0]
            score = float(p[5])  # full sequence score (col 7, 1-based)
            genome = prot.split("__")[0]
            # BaiE 自定义阈值: score>=50
            if fam == "BaiE_final" and score < 50:
                continue
            fam_by_genome.setdefault(genome, set()).add(fam)
            if fam == "BaiE_final":
                baiE_scores[genome] = max(baiE_scores.get(genome, 0), score)

fams = sorted({f for s in fam_by_genome.values() for f in s})
genomes = sorted(fam_by_genome.keys())
with open(f"{BASE}/genome_family.tsv", "w") as o:
    o.write("genome\t" + "\t".join(fams) + "\n")
    for g in genomes:
        o.write(g + "\t" + "\t".join("1" if f in fam_by_genome[g] else "0" for f in fams) + "\n")

meta = {
    "n_genomes_with_hits": len(genomes),
    "n_families_detected": len(fams),
    "threshold_88": "--cut_ga",
    "threshold_27": "-E 1e-3",
    "BaiE_custom": "score>=50 (本项目pilot经验阈值, 待校准)",
    "hmmsearch_version": subprocess.run(["hmmsearch", "-h"], capture_output=True, text=True).stdout.splitlines()[1].strip() if subprocess.run(["hmmsearch", "-h"], capture_output=True, text=True).stdout else "unknown",
    "finished": time.strftime("%Y-%m-%d %H:%M:%S"),
}
with open(f"{BASE}/step2_meta.json", "w") as j:
    json.dump(meta, j, indent=2)
print(f"HMM DONE: genomes_with_hits={len(genomes)} families_detected={len(fams)}", flush=True)
print("FAMILIES:", ",".join(fams), flush=True)
