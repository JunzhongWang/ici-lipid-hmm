#!/usr/bin/env python3
"""K0 核验: eggNOG.tsv KO 覆盖 + 蛋白ID格式对齐 (决定 K1 链路可行性)."""
import sys

EGG = "/data/gunjur_A/uhgp-90/uhgp-90_eggNOG.tsv"
FAA_UHGG = "/data/ref/uhgp-90/uhgp-90.faa"
FAA_PROJ = "/data/gunjur_A/all_proteins.faa"

def sep():
    print("=" * 60, flush=True)

# 1) KO 覆盖
n = ko = 0
seen = set()
with open(EGG) as fh:
    header = fh.readline().rstrip().split(chr(9))
    ki = header.index("KEGG_ko")
    ei = header.index("EC")
    ogi = header.index("eggNOG_OGs")
    for line in fh:
        n += 1
        p = line.rstrip().split(chr(9))
        if len(p) > ki and p[ki] not in ("-", "", "NULL"):
            ko += 1
            for t in p[ki].split(","):
                t = t.strip()
                if t:
                    seen.add(t)
print("HEADER:", header, flush=True)
print(f"total_rows={n} rows_with_KEGG_ko={ko} pct={ko/n*100:.1f}% unique_KO={len(seen)}", flush=True)

# 2) 蛋白ID格式
sep()
print("UHGG faa heads:", flush=True)
with open(FAA_UHGG) as fh:
    c = 0
    for line in fh:
        if line.startswith(">"):
            print("  " + line.rstrip()[:90], flush=True)
            c += 1
            if c >= 3:
                break
print("PROJECT faa heads:", flush=True)
with open(FAA_PROJ) as fh:
    c = 0
    for line in fh:
        if line.startswith(">"):
            print("  " + line.rstrip()[:90], flush=True)
            c += 1
            if c >= 3:
                break
# eggNOG query 样本
sep()
print("eggNOG #query samples:", flush=True)
with open(EGG) as fh:
    fh.readline()
    c = 0
    for line in fh:
        print("  " + line.split(chr(9))[0], flush=True)
        c += 1
        if c >= 3:
            break
print("K0_CHECK_DONE", flush=True)
