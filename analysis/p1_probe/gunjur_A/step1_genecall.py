#!/usr/bin/env python3
"""路线A step1: 解压1,397菌株基因组 + pyrodigal gene-call -> per-genome蛋白FASTA.
断点续跑: 已生成且非空的蛋白FASTA跳过. 并行度由外部NICE/线程控制.
输入: /data/custom_ref_genomes.tar.gz (Zenodo 10450122)
输出: /data/gunjur_A/genomes/<genome_id>.fa (解压), /data/gunjur_A/proteins/<genome_id>.faa
"""
import os, sys, tarfile, glob, hashlib, json, time

BASE = "/data/gunjur_A"
GEN = f"{BASE}/genomes"
PRO = f"{BASE}/proteins"
TAR = "/data/custom_ref_genomes.tar.gz"
os.makedirs(GEN, exist_ok=True)
os.makedirs(PRO, exist_ok=True)

def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for c in iter(lambda: f.read(1 << 20), b""):
            h.update(c)
    return h.hexdigest()

# 1) 解压 (断点: 基因组目录非空即跳过)
existing = glob.glob(f"{GEN}/*.fa")
if len(existing) >= 1000:
    print(f"EXTRACT SKIP: {len(existing)} genomes already present", flush=True)
else:
    print(f"EXTRACT start {time.strftime('%H:%M:%S')}", flush=True)
    with tarfile.open(TAR, "r:gz") as t:
        members = [m for m in t.getmembers() if m.isfile() and m.name.lower().endswith((".fa", ".fna", ".fasta"))]
        print(f"  members={len(members)}", flush=True)
        for i, m in enumerate(members):
            base = os.path.basename(m.name)
            dst = f"{GEN}/{base}"
            if os.path.exists(dst) and os.path.getsize(dst) > 0:
                continue
            src = t.extractfile(m)
            with open(dst, "wb") as o:
                o.write(src.read())
    print(f"EXTRACT done {time.strftime('%H:%M:%S')} total={len(glob.glob(f'{GEN}/*.fa'))}", flush=True)

# 2) gene-call (断点: 蛋白FASTA非空跳过)
import pyrodigal
genomes = sorted(glob.glob(f"{GEN}/*.fa"))
print(f"GENECALL: {len(genomes)} genomes", flush=True)
done = 0
skip = 0
t0 = time.time()
for i, gf in enumerate(genomes):
    gid = os.path.basename(gf).replace(".fa", "").replace(".fna", "").replace(".fasta", "")
    out = f"{PRO}/{gid}.faa"
    if os.path.exists(out) and os.path.getsize(out) > 0:
        skip += 1
        continue
    seqs = {}
    name = None
    with open(gf) as f:
        for line in f:
            line = line.strip()
            if line.startswith(">"):
                name = line[1:].split()[0]
                seqs[name] = []
            elif name and line:
                seqs[name].append(line)
    orf_finder = pyrodigal.GeneFinder(meta=True)
    tmp = out + ".tmp"
    nprot = 0
    with open(tmp, "w") as o:
        for cid, seqparts in seqs.items():
            seq = "".join(seqparts)
            genes = orf_finder.find_genes(seq)
            for j, gene in enumerate(genes):
                prot = gene.translate()
                o.write(f">{gid}__{cid}__{j}\n{prot}\n")
                nprot += 1
    os.replace(tmp, out)
    done += 1
    if (i + 1) % 100 == 0:
        print(f"  [{i+1}/{len(genomes)}] done={done} skip={skip} elapsed={time.time()-t0:.0f}s", flush=True)

meta = {
    "n_genomes": len(genomes),
    "n_protein_fasta": len(glob.glob(f"{PRO}/*.faa")),
    "total_proteins": 0,  # filled below
    "tar_sha256": sha(TAR),
    "pyrodigal_version": pyrodigal.__version__,
    "params": "GeneFinder(meta=True), translate()",
    "finished": time.strftime("%Y-%m-%d %H:%M:%S"),
}
meta["total_proteins"] = sum(sum(1 for line in open(f) if line.startswith(">")) for f in glob.glob(f"{PRO}/*.faa"))
with open(f"{BASE}/step1_meta.json", "w") as j:
    json.dump(meta, j, indent=2)
print(f"GENECALL DONE: genomes={len(genomes)} done={done} skip={skip} proteins={meta['total_proteins']} elapsed={time.time()-t0:.0f}s", flush=True)
