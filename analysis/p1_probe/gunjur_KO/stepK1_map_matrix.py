#!/usr/bin/env python3
"""K1 step2: DIAMOND hits -> genome x KO 二元矩阵.

输入:
  - /data/gunjur_A/ko_diamond/chunk_*.tsv  (f6: qseqid sseqid pident ... evalue bitscore)
  - /data/gunjur_A/uhgp-90/uhgp-90_eggNOG.tsv (#query ... KEGG_ko ...)
输出:
  - /data/gunjur_A/genome_ko.tsv  (genome \t KO1 \t KO2 ... 二元 0/1)
  - /data/gunjur_A/ko_map_meta.json

映射链: qseqid(genome__contig__j) -> genome; sseqid(MGYG...) -> eggNOG #query -> KEGG_ko
阈值已在 blastp -e 1e-5 施加; 这里取每个 genome 的 KO 并集 (基因家族层面遗传潜力).
"""
import os, glob, json, csv

BASE = "/data/gunjur_A"
EGG = f"{BASE}/uhgp-90/uhgp-90_eggNOG.tsv"
HITS = f"{BASE}/ko_diamond"

# 1) UHGG蛋白 -> KO 集合 (流式, 只取 KEGG_ko 列)
print("Loading eggNOG KEGG_ko map ...", flush=True)
prot2ko = {}
with open(EGG) as fh:
    header = fh.readline().rstrip().split("\t")
    qi = header.index("#query")
    ki = header.index("KEGG_ko")
    for line in fh:
        p = line.rstrip("\n").split("\t")
        if len(p) <= ki:
            continue
        ko = p[ki]
        if ko in ("-", "", "NULL"):
            continue
        kos = tuple(sorted({t.strip() for t in ko.split(",") if t.strip() and t.strip() != "-"}))
        if kos:
            prot2ko[p[qi]] = kos
print(f"  proteins_with_KO={len(prot2ko)}", flush=True)

# 2) 读 diamond hits, genome -> KO set
genome_kos = {}
n_hit = n_withko = 0
for tsv in sorted(glob.glob(f"{HITS}/chunk_*.tsv")):
    with open(tsv) as fh:
        for line in fh:
            p = line.rstrip("\n").split("\t")
            if len(p) < 2:
                continue
            n_hit += 1
            q, s = p[0], p[1]
            genome = q.split("__")[0]
            kos = prot2ko.get(s)
            if kos:
                n_withko += 1
                genome_kos.setdefault(genome, set()).update(kos)
print(f"  diamond_hits={n_hit} hits_with_KO={n_withko} genomes_with_KO={len(genome_kos)}", flush=True)

# 3) 写 genome x KO 二元矩阵
all_kos = sorted({k for s in genome_kos.values() for k in s})
genomes = sorted(genome_kos.keys())
print(f"  matrix {len(genomes)} genomes x {len(all_kos)} KOs", flush=True)
with open(f"{BASE}/genome_ko.tsv", "w") as o:
    o.write("genome\t" + "\t".join(all_kos) + "\n")
    for g in genomes:
        gs = genome_kos[g]
        o.write(g + "\t" + "\t".join("1" if k in gs else "0" for k in all_kos) + "\n")

meta = {
    "n_genomes_with_KO": len(genomes),
    "n_KOs": len(all_kos),
    "n_diamond_hits": n_hit,
    "n_hits_with_KO": n_withko,
    "mapping": "qseqid(genome__contig__j)->genome; sseqid(MGYG)->eggNOG#query->KEGG_ko",
    "threshold": "blastp --fast -k1 -e1e-5 (very-sensitive abandoned: 100k prots >6min, extrapolated 60+h)",
    "source": "UHGG uhgp-90_eggNOG.tsv (KEGG_ko column, 47.2% coverage, 9885 unique KO)",
}
with open(f"{BASE}/ko_map_meta.json", "w") as j:
    json.dump(meta, j, indent=2, ensure_ascii=False)
print("KO_MATRIX_DONE", flush=True)
print(json.dumps(meta, indent=2, ensure_ascii=False), flush=True)
