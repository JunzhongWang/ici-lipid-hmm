#!/usr/bin/env python3
"""Aggregate DIAMOND read->protein hits + HMM protein->family mapping into
per-sample HMM-family counts.

Usage: aggregate.py <diamond.tsv> <hmm_annot_dir> <out.tsv>

DIAMOND (-f 6): col0=read_id, col1=protein_id
HMM domtblout: lines starting with '#' are comments; col0=protein_id, col3=family_name
A protein may hit multiple families -> count read once per family (presence per family).
Output: family \t read_count (sorted), plus header.
"""
import sys, os, glob, collections

dia, ann_dir, out = sys.argv[1], sys.argv[2], sys.argv[3]

# 1. protein -> set(families)
prot2fam = collections.defaultdict(set)
for dt in glob.glob(os.path.join(ann_dir, '*', '*.domtbl')):
    fam = os.path.basename(dt).replace('.domtbl', '')
    with open(dt, errors='ignore') as fh:
        for line in fh:
            if line.startswith('#') or not line.strip():
                continue
            prot = line.split()[0]
            prot2fam[prot].add(fam)

# 2. read -> proteins (from DIAMOND, -k1 so ~1 protein/read but keep all)
read_prots = collections.defaultdict(set)
with open(dia, errors='ignore') as fh:
    for line in fh:
        p = line.rstrip('\n').split('\t')
        if len(p) < 2:
            continue
        read_prots[p[0]].add(p[1])

# 3. family -> number of reads with >=1 protein in that family
fam_reads = collections.Counter()
for read, prots in read_prots.items():
    fams = set()
    for pr in prots:
        fams |= prot2fam.get(pr, set())
    for fam in fams:
        fam_reads[fam] += 1

with open(out, 'w') as fh:
    fh.write('family\tread_count\n')
    for fam, c in fam_reads.most_common():
        fh.write(f'{fam}\t{c}\n')

sys.stderr.write(f'aggregate: {len(prot2fam)} annotated proteins, '
                 f'{len(read_prots)} reads, {len(fam_reads)} families with hits\n')
