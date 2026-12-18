#!/usr/bin/env python3
"""F1-C S6 · 降采样检出限校准 -> D90(f)（本地草稿；未上传云端、未执行）。

依据：设计 §3.2；契约 §2；CW-20261218-04 §3.2/§3.3（数据契约 + A1/A2 聚合口径）。
输入：qc_table.tsv、rna_read_assignments.tsv、f1c_fastq_manifest.tsv、s2_seed.env。
输出：d90_by_family.tsv、saturation_curve.tsv。

纪律：校准集名单必须由 --calibration-samples 显式给出（设计附录 A 的 #5/#6/#15
      及「其余按 QC 后有效 mRNA reads 再定」尚待设计层定案），脚本绝不自行挑样本；
      所有阈值/档位/目标比例取自 s2_params.env，零硬编码。
"""
import argparse
import os
from collections import defaultdict

from f1c_common import (Abort, add_common_args, as_float, as_int, deterministic_u,
                        fail, fmt6, is_na, load_params, median, need_param,
                        read_tsv, resolve, run_main, sample_run_map, write_tsv)

QC_COLS = ['run', 'raw', 'post_trim', 'post_host', 'post_rrna',
           'effective_mRNA', 'rRNA_residual_rate', 'qc_flag']
ASG_COLS = ['read_id', 'sample', 'family', 'gene_id', 'coverage_frac']
D90_COLS = ['family', 'n_calibration_samples', 'N_f_100', 'D90_reads', 'calibratable', 'note']
CURVE_COLS = ['family', 'sample', 'level_pct', 'nominal_effective_mRNA_reads',
              'RNA_reads', 'coverage_frac', 'detected', 'N_f_d']

HERE = os.path.dirname(os.path.abspath(__file__))


def main():
    ap = argparse.ArgumentParser()
    add_common_args(ap)
    ap.add_argument('--seed-file', default=os.path.join(HERE, '..', 's2', 's2_seed.env'))
    ap.add_argument('--calibration-samples', required=True,
                    help='comma-separated sample_alias list (design decision; never invented here)')
    a = ap.parse_args()
    p, out, manifest = resolve(a, HERE)

    levels = [int(x) for x in need_param(p, 'DOWNSAMPLE_LEVELS').split()]
    if not levels or 100 not in levels:
        fail(f'DOWNSAMPLE_LEVELS must contain 100: {levels}')
    levels = sorted(levels)
    target = as_float(need_param(p, 'D90_TARGET_FRAC'), 'D90_TARGET_FRAC')
    min_reads = as_int(need_param(p, 'RNA_HIT_MIN_READS'), 'RNA_HIT_MIN_READS')
    min_cov = as_float(need_param(p, 'RNA_HIT_MIN_COV_FRAC'), 'RNA_HIT_MIN_COV_FRAC')
    seed_p = load_params(a.seed_file)
    seed = need_param(seed_p, 'RANDOM_SEED')

    calib = [s.strip() for s in a.calibration_samples.split(',') if s.strip()]
    if not calib:
        fail('empty --calibration-samples')

    run2sample = sample_run_map(manifest)
    _, qc_rows = read_tsv(os.path.join(out, 'qc_table.tsv'), QC_COLS)
    eff_by_sample, flag_by_sample = {}, {}
    for r in qc_rows:
        s = run2sample.get(r['run'])
        if s is None:
            fail(f'qc_table run has no RNA-Seq manifest row: {r["run"]}')
        eff_by_sample[s] = as_int(r['effective_mRNA'], f'effective_mRNA of {s}')
        flag_by_sample[s] = r['qc_flag']
    for s in calib:
        if s not in eff_by_sample:
            fail(f'calibration sample absent from qc_table.tsv: {s}')
        if flag_by_sample[s] != 'PASS':
            fail(f'calibration sample is not qc_flag=PASS: {s} (got {flag_by_sample[s]})')

    _, asg = read_tsv(os.path.join(out, 'rna_read_assignments.tsv'), ASG_COLS)

    # A1：按 read_id 用定案种子派生确定性均匀数，档位包含则保留；不重跑比对。
    # 聚合键 = (sample, family, level)，内存与 115×17×5 同阶，不随 reads 数增长。
    reads = defaultdict(int)
    covsum = defaultdict(float)
    families = set()
    for r in asg:
        s, f = r['sample'], r['family']
        if s not in calib:
            continue
        families.add(f)
        cf = as_float(r['coverage_frac'], 'coverage_frac')
        if not 0 <= cf <= 1:
            fail(f'coverage_frac out of [0,1]: {cf}')
        u = deterministic_u(seed, r['read_id'])
        for lv in levels:
            if u <= lv / 100:
                k = (s, f, lv)
                reads[k] += 1
                covsum[k] += cf

    detected = {}
    for (s, f, lv), n in reads.items():
        cov = covsum[(s, f, lv)] / n if n else 0.0
        detected[(s, f, lv)] = 1 if (n >= min_reads and cov >= min_cov) else 0
    # 未出现任何保留 read 的 (sample, family, level) 视作 0 reads / detected=0

    nominal = {(s, lv): int(eff_by_sample[s] * lv / 100) for s in calib for lv in levels}
    n_f = defaultdict(int)
    for f in families:
        for lv in levels:
            n_f[(f, lv)] = sum(detected.get((s, f, lv), 0) for s in calib)

    # A2：从最浅档向 100% 档扫描，首个满足 N_f(d) >= target*N_f(100) 的档；
    #     标称深度跨校准样本取中位数（取整数下限）。
    d90_rows, curve_rows = [], []
    for f in sorted(families):
        n100 = n_f[(f, 100)]
        d90, note, calibratable = 'NA', '', 0
        if n100 == 0:
            note = 'N_f(100%)=0; family not calibratable in this cohort'
        else:
            for lv in levels:
                if n_f[(f, lv)] >= target * n100:
                    m = median([nominal[(s, lv)] for s in calib])
                    d90, calibratable = int(m), 1
                    note = f'first passing level={lv}% (target_frac={fmt6(target)})'
                    break
            if not calibratable:
                note = 'no downsample level reaches target fraction of N_f(100%)'
        d90_rows.append(dict(family=f, n_calibration_samples=len(calib), N_f_100=n100,
                             D90_reads=d90, calibratable=calibratable, note=note))
        for s in calib:
            for lv in levels:
                n = reads.get((s, f, lv), 0)
                cov = covsum.get((s, f, lv), 0.0) / n if n else 0.0
                d = detected.get((s, f, lv), 0)
                curve_rows.append(dict(family=f, sample=s, level_pct=lv,
                                       nominal_effective_mRNA_reads=nominal[(s, lv)],
                                       RNA_reads=n, coverage_frac=fmt6(cov),
                                       detected=d, N_f_d=n_f[(f, lv)]))

    write_tsv(os.path.join(out, 'd90_by_family.tsv'), D90_COLS, d90_rows)
    write_tsv(os.path.join(out, 'saturation_curve.tsv'), CURVE_COLS, curve_rows)
    n_ok = sum(1 for r in d90_rows if r['calibratable'] == 1)
    print(f'S6 DONE: families={len(d90_rows)} calibratable={n_ok} '
          f'calibration_samples={len(calib)} levels={levels} rows={len(curve_rows)}')
    print('NOTE: families absent from rna_read_assignments.tsv are not invented here; '
          'they enter the unassessable list in S7 via HMM manifest.')


if __name__ == '__main__':
    run_main(main)
