#!/usr/bin/env python3
"""F1-C S8 · 20 次按 RNA reads 数分层标签置换 -> CR 零分布（本地草稿；未上传、未执行）。

依据：设计 §4.4；契约 §2；CW-20261218-04 §2.2/§3.3(A3)。
硬前置：s2_run_manifest.json 的 random_seed 必须已定案（非 UNSET），否则 ABORT。
统计边界：N_PERMUTATIONS=20 的最小零分布分辨率 1/(20+1) ≈ 0.0476；
          只作描述性零分布参照，不产出 p 值、不宣称显著性、不做 FDR。
"""
import argparse
import json
import os
import random
from collections import defaultdict

from f1c_common import (add_common_args, as_int, fail, fmt6, median, need_param,
                        read_tsv, resolve, run_main, sample_run_map, write_tsv)

QC_COLS = ['run', 'raw', 'post_trim', 'post_host', 'post_rrna',
           'effective_mRNA', 'rRNA_residual_rate', 'qc_flag']
ASS_COLS = ['family', 'sample', 'DNA_hit', 'RNA_hit', 'effective_mRNA_reads',
            'D90_reads', 'qc_flag', 'positive_control_ok', 'assessable', 'state']
NULL_COLS = ['perm_id', 'seed', 'CR_null']
SUM_COLS = ['n_permutations', 'min_resolution', 'CR_observed', 'verdict']
VERDICT_TAIL = '描述性零分布参照，不得作显著性宣称'
HERE = os.path.dirname(os.path.abspath(__file__))


def main():
    ap = argparse.ArgumentParser()
    add_common_args(ap)
    a = ap.parse_args()
    p, out, manifest = resolve(a, HERE)

    n_perm = as_int(need_param(p, 'N_PERMUTATIONS'), 'N_PERMUTATIONS')
    mf = os.path.join(out, 's2_run_manifest.json')
    if not os.path.isfile(mf):
        fail(f'prerequisite missing: {mf}')
    with open(mf, encoding='utf-8') as fh:
        m = json.load(fh)
    seed_raw = str(m.get('random_seed', 'UNSET'))
    if seed_raw.startswith('UNSET') or not seed_raw.isdigit():
        fail(f'random_seed not registered in {mf}: {seed_raw!r}')
    seed = int(seed_raw)

    _, qc = read_tsv(os.path.join(out, 'qc_table.tsv'), QC_COLS)
    run2sample = sample_run_map(manifest)
    eff = {}
    for r in qc:
        s = run2sample.get(r['run'])
        if s is None:
            fail(f'qc_table run has no RNA-Seq manifest row: {r["run"]}')
        eff[s] = as_int(r['effective_mRNA'], 'effective_mRNA')

    _, ass = read_tsv(os.path.join(out, 'assessability_matrix.tsv'), ASS_COLS)
    rna_vec = defaultdict(dict)   # sample -> {family: RNA_hit}
    assessable = []
    for r in ass:
        rna_vec[r['sample']][r['family']] = as_int(r['RNA_hit'], 'RNA_hit')
        if as_int(r['assessable'], 'assessable') == 1:
            assessable.append((r['family'], r['sample']))
    samples = sorted({s for _, s in assessable})
    if not samples:
        fail('no assessable unit; permutation is undefined (report NA, do not invent)')
    m_depth = median([eff[s] for s in samples if s in eff])
    layers = {'low': [], 'high': []}
    for s in samples:
        if s not in eff or m_depth is None:
            fail(f'no effective mRNA depth for assessable sample {s}')
        layers['low' if eff[s] <= m_depth else 'high'].append(s)

    cr_obs_den = len(assessable)
    cr_obs_num = sum(rna_vec[s].get(f, 0) for f, s in assessable)
    cr_obs = cr_obs_num / cr_obs_den if cr_obs_den else None

    rng = random.Random(seed)
    null_rows = []
    for i in range(1, n_perm + 1):
        # A3：层内打乱配对标签，DNA/QC/D90 侧保持不动，只重排 RNA 侧向量
        shuffled = {}
        for group in layers.values():
            g = list(group)
            perm = list(g)
            rng.shuffle(perm)
            for src, dst in zip(g, perm):
                shuffled[src] = dst
        num = sum(rna_vec[shuffled[s]].get(f, 0) for f, s in assessable)
        null_rows.append(dict(perm_id=i, seed=seed, CR_null=fmt6(num / cr_obs_den)))

    vals = [float(r['CR_null']) for r in null_rows]
    lo, hi = min(vals), max(vals)
    # 与零分布比较时用同一 fmt6 精度归一，避免 6 位小数舍入把「落在范围内」误判成「偏离」
    cr_cmp = None if cr_obs is None else float(fmt6(cr_obs))
    if cr_cmp is not None and lo <= cr_cmp <= hi:
        verdict = f'真实配对 CR 落在零分布范围内，与零分布不可区分 → 降级结论，不得宣称 realization 证据；{VERDICT_TAIL}'
    else:
        verdict = f'真实配对 CR 偏离零分布范围（描述性观察，非显著性检验）；{VERDICT_TAIL}'
    summary = [dict(n_permutations=n_perm, min_resolution=fmt6(1 / (n_perm + 1)),
                    CR_observed=fmt6(cr_obs), verdict=verdict)]

    write_tsv(os.path.join(out, 'permutation_null.tsv'), NULL_COLS, null_rows)
    write_tsv(os.path.join(out, 'permutation_summary.tsv'), SUM_COLS, summary)
    print(f'S8 DONE: permutations={n_perm} seed={seed} layers='
          f'low:{len(layers["low"])}/high:{len(layers["high"])} '
          f'CR_observed={fmt6(cr_obs)} null_range=[{fmt6(lo)},{fmt6(hi)}] '
          f'min_resolution={fmt6(1 / (n_perm + 1))}')
    print('NOTE: descriptive null only; no p-value, no significance claim (CW-20261218-04 §2.2).')


if __name__ == '__main__':
    run_main(main)
