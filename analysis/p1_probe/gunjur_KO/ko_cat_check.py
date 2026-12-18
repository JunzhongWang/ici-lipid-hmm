#!/usr/bin/env python3
"""核验 KEGG BRITE ko00001 对本项目 7660 KO 的功能大类覆盖。"""
import re
from collections import defaultdict

B = "/tmp/ko00001.brite"
with open("/data/gunjur_A/genome_ko.tsv") as f:
    hdr = f.readline().rstrip("\n").split("\t")[1:]
our = set(k.replace("ko:", "") for k in hdr)
print("project KOs:", len(our))

curA = None
ko2A = defaultdict(set)
A_names = {}
with open(B) as f:
    for line in f:
        s = line.rstrip()
        m = re.match(r"^A(\d{5})\s+(.+)$", s)
        if m:
            curA = m.group(1)
            A_names[curA] = m.group(2).strip()
            continue
        m = re.match(r"^D\s+(K\d+)\s", s)
        if m and curA:
            ko2A[m.group(1)].add(curA)

print("top-level A categories:", len(A_names))
for a in sorted(A_names):
    print("   ", a, A_names[a])

covered = 0
miss = 0
A_hits = defaultdict(set)
for k in our:
    if k in ko2A:
        covered += 1
        for a in ko2A[k]:
            A_hits[a].add(k)
    else:
        miss += 1
print("covered KOs:", covered, "/", len(our), "miss:", miss)
print("KO count per top-level A:")
for a in sorted(A_hits, key=lambda x: -len(A_hits[x])):
    nm = A_names.get(a, "?")
    print("    %s %-38s %d" % (a, nm, len(A_hits[a])))

mult = defaultdict(int)
for k in our:
    if k in ko2A:
        mult[len(ko2A[k])] += 1
print("categories-per-KO dist:", dict(sorted(mult.items())))
