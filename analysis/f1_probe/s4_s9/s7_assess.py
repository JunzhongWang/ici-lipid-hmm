#!/usr/bin/env python3
"""F1-C S7 · 三层判定 + ADR/CR/AGR + 分层报告（本地草稿；未上传云端、未执行）。

依据：设计 §3.1/§3.2(4)/§3.3/§3.4；契约 §6；CW-20261218-04 §3.2（列契约）。
硬闸门：S3 报告必须含 `S3_gate PASS`，否则 ABORT 且不写任何估计量（设计 §5 S3 行）。
所有判据取 s2_params.env，零硬编码；上游未产出的分层维度写 NA 并注明，绝不伪造。
"""
import argparse
import os
from collections import defaultdict

from f1c_common import (add_common_args, as_float, as_int, fail, fmt6, is_na,
                        median, need_param, family_source, read_tsv, resolve,
                        run_main, sample_run_map, write_tsv)

QC_COLS = ['run', 'raw', 'post_trim', 'post_host', 'post_rrna',
           'effective_mRNA', 'rRNA_residual_rate', 'qc_flag']
MATRIX_COLS = ['family', 'sample', 'DNA_hit', 'DNA_abundance', 'RNA_hit',
               'RNA_reads', 'effective_mRNA_reads', 'qc_flag']
D90_COLS = ['family', 'n_calibration_samples', 'N_f_100', 'D90_reads', 'calibratable', 'note']
S3_COLS = ['check', 'status', 'detail']
ASS_COLS = ['family', 'sample', 'DNA_hit', 'RNA_hit', 'effective_mRNA_reads',
            'D90_reads', 'qc_flag', 'positive_control_ok', 'assessable', 'state']
EST_COLS = ['estimator', 'value', 'n_numerator', 'n_denominator', 'stratum', 'note']
STRAT_COLS = ['estimator', 'dimension', 'stratum', 'value', 'n_numerator', 'n_denominator']
FAIL_COLS = ['family', 'sample', 'state', 'cause_dimension', 'detail']

DIMENSIONS = ['DNA_abundance', 'gene_length', 'family_source',
              'effective_mRNA_reads', 'GC', 'rRNA_residual_rate', 'assembly_depth']
HERE = os.path.dirname(os.path.abspath(__file__))


def ratio(num, den):
    return (fmt6(num / den) if den else 'NA')


def main():
    ap = argparse.ArgumentParser()
    add_common_args(ap)
    a = ap.parse_args()
    p, out, manifest = resolve(a, HERE)

    need_param(p, 'D90_TARGET_FRAC')  # 阈值只在 S6 使用；此处仅确认快照完整
    run2sample = sample_run_map(manifest)

    # S3 硬闸门（先于任何产物写出）
    _, s3 = read_tsv(os.path.join(out, 's3', 's3_control_report.tsv'), S3_COLS)
    gate = [r for r in s3 if r['check'] == 'S3_gate']
    if len(gate) != 1 or gate[0]['status'] != 'PASS':
        fail('S3_gate != PASS; biological interpretation is forbidden (design §5)')

    _, qc = read_tsv(os.path.join(out, 'qc_table.tsv'), QC_COLS)
    resid_by_sample = {}
    for r in qc:
        s = run2sample.get(r['run'])
        if s is None:
            fail(f'qc_table run has no RNA-Seq manifest row: {r["run"]}')
        resid_by_sample[s] = None if is_na(r['rRNA_residual_rate']) else as_float(r['rRNA_residual_rate'], 'rRNA_residual_rate')

    _, dna = read_tsv(os.path.join(out, 'dna_family_matrix.tsv'), MATRIX_COLS)
    _, rna = read_tsv(os.path.join(out, 'rna_family_matrix.tsv'), MATRIX_COLS)
    _, d90 = read_tsv(os.path.join(out, 'd90_by_family.tsv'), D90_COLS)

    dna_idx = {(r['family'], r['sample']): r for r in dna}
    rna_idx = {(r['family'], r['sample']): r for r in rna}
    if len(dna_idx) != len(dna) or len(rna_idx) != len(rna):
        fail('duplicate (family,sample) key in family matrix')
    if set(dna_idx) != set(rna_idx):
        fail(f'DNA/RNA matrix key sets differ: {len(set(dna_idx) ^ set(rna_idx))} keys')
    d90_idx = {r['family']: r for r in d90}
    src = family_source(need_param(p, 'HMM_MANIFEST'))

    ass_rows = []
    for key in sorted(dna_idx):
        f, s = key
        d, r = dna_idx[key], rna_idx[key]
        dh = as_int(d['DNA_hit'], 'DNA_hit')
        rh = as_int(r['RNA_hit'], 'RNA_hit')
        eff = as_int(r['effective_mRNA_reads'], 'effective_mRNA_reads')
        flag = r['qc_flag']
        if d['qc_flag'] != flag:
            fail(f'qc_flag conflict between DNA/RNA matrix at {key}')
        drow = d90_idx.get(f)
        d90v = None if drow is None or is_na(drow['D90_reads']) else as_int(drow['D90_reads'], 'D90_reads')
        assessable = 1 if (dh == 1 and flag == 'PASS' and d90v is not None and eff >= d90v) else 0
        if dh == 1 and rh == 1:
            state = 'consistent'
        elif dh == 1 and rh == 0:
            state = 'candidate_silenced' if assessable else 'below_LOD'
        elif dh == 0 and rh == 1:
            state = 'annotation_gap'
        else:
            state = 'uninformative'
        ass_rows.append(dict(family=f, sample=s, DNA_hit=dh, RNA_hit=rh,
                             effective_mRNA_reads=eff, D90_reads=d90v if d90v is not None else 'NA',
                             qc_flag=flag, positive_control_ok=1,
                             assessable=assessable, state=state))

    # 四估计量（描述性）
    dp = [r for r in ass_rows if r['DNA_hit'] == 1]
    assess = [r for r in ass_rows if r['assessable'] == 1]
    rp = [r for r in ass_rows if r['RNA_hit'] == 1]
    est = [
        dict(estimator='ADR', value=ratio(len(assess), len(dp)),
             n_numerator=len(assess), n_denominator=len(dp), stratum='all',
             note='primary endpoint; low ADR is itself a result' if dp else 'no D+ unit'),
        dict(estimator='CR', value=ratio(sum(r['RNA_hit'] for r in assess), len(assess)),
             n_numerator=sum(r['RNA_hit'] for r in assess), n_denominator=len(assess),
             stratum='assessable_only', note='conditional on assessable units; never extrapolated' if assess else 'no assessable unit'),
    ]
    by_src = defaultdict(list)
    for r in rp:
        by_src[src.get(r['family'], 'NA')].append(r)
    for k in sorted(by_src):
        gap = [r for r in by_src[k] if r['DNA_hit'] == 0]
        est.append(dict(estimator='AGR', value=ratio(len(gap), len(by_src[k])),
                        n_numerator=len(gap), n_denominator=len(by_src[k]),
                        stratum=f'family_source={k}', note='panel sensitivity upper bound; not novel gene discovery'))

    # 分层报告：7 维全列；上游未产出的 3 维标 NA，不伪造
    def half(values):
        m = median(values)
        return (lambda v: 'low' if v <= m else 'high') if m is not None else None

    def na_row(dim):
        return dict(estimator='ADR', dimension=dim, stratum='NA', value='NA',
                    n_numerator='NA', n_denominator='NA')

    strat = []
    for dim in DIMENSIONS:
        if dim in ('gene_length', 'GC', 'assembly_depth'):
            strat.append(na_row(dim))
            continue
        if not dp:
            strat.append(na_row(dim))
            continue
        if dim == 'family_source':
            buckets = defaultdict(list)
            for r in dp:
                buckets[src.get(r['family'], 'NA')].append(r)
        elif dim == 'DNA_abundance':
            vals = [as_float(dna_idx[(r['family'], r['sample'])]['DNA_abundance'], 'DNA_abundance') for r in dp]
            f = half(vals)
            buckets = defaultdict(list)
            for r in dp:
                v = as_float(dna_idx[(r['family'], r['sample'])]['DNA_abundance'], 'DNA_abundance')
                buckets[f(v)].append(r)
        elif dim == 'effective_mRNA_reads':
            f = half([r['effective_mRNA_reads'] for r in dp])
            buckets = defaultdict(list)
            for r in dp:
                buckets[f(r['effective_mRNA_reads'])].append(r)
        else:  # rRNA_residual_rate
            vals = [resid_by_sample.get(r['sample']) for r in dp]
            vals = [v for v in vals if v is not None]
            f = half(vals)
            buckets = defaultdict(list)
            for r in dp:
                v = resid_by_sample.get(r['sample'])
                if v is not None and f:
                    buckets[f(v)].append(r)
        for k in sorted(buckets):
            b = buckets[k]
            n = sum(1 for r in b if r['assessable'] == 1)
            strat.append(dict(estimator='ADR', dimension=dim, stratum=str(k), value=ratio(n, len(b)),
                              n_numerator=n, n_denominator=len(b)))

    # 失效清单：只登记可实证的成因，不确定不归因
    resid_vals = [v for v in resid_by_sample.values() if v is not None]
    resid_med = median(resid_vals)
    fails = []
    for r in ass_rows:
        if r['state'] in ('below_LOD', 'candidate_silenced') or (r['DNA_hit'] == 1 and not r['assessable']):
            if r['qc_flag'] != 'PASS':
                fails.append(dict(family=r['family'], sample=r['sample'], state=r['state'],
                                  cause_dimension='depth', detail='qc_flag != PASS; excluded from biological interpretation'))
            elif is_na(r['D90_reads']):
                fails.append(dict(family=r['family'], sample=r['sample'], state=r['state'],
                                  cause_dimension='panel_gap', detail='family not calibratable in S6 (D90=NA)'))
            else:
                fails.append(dict(family=r['family'], sample=r['sample'], state=r['state'],
                                  cause_dimension='depth',
                                  detail=f'effective_mRNA_reads={r["effective_mRNA_reads"]} < D90={r["D90_reads"]}'))
            v = resid_by_sample.get(r['sample'])
            if v is not None and resid_med is not None and v > resid_med:
                fails.append(dict(family=r['family'], sample=r['sample'], state=r['state'],
                                  cause_dimension='rRNA_residual',
                                  detail=f'rRNA_residual_rate={fmt6(v)} above cohort median {fmt6(resid_med)}'))

    write_tsv(os.path.join(out, 'assessability_matrix.tsv'), ASS_COLS, ass_rows)
    write_tsv(os.path.join(out, 'estimators.tsv'), EST_COLS, est)
    write_tsv(os.path.join(out, 'stratified_report.tsv'), STRAT_COLS, strat)
    write_tsv(os.path.join(out, 'failure_list.tsv'), FAIL_COLS, fails)
    print(f'S7 DONE: units={len(ass_rows)} D+={len(dp)} assessable={len(assess)} '
          f'ADR={est[0]["value"]} CR={est[1]["value"]} strat_rows={len(strat)} failure_rows={len(fails)}')
    print('NOTE: gene_length / GC / assembly_depth dimensions are NA (upstream columns not produced); '
          'they become available only after the S4 assembly probe.')


if __name__ == '__main__':
    run_main(main)
