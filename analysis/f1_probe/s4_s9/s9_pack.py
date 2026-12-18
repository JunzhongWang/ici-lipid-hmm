#!/usr/bin/env python3
"""F1-C S9 · 开源流程打包（本地草稿；未上传云端、未执行）。

依据：设计 §5 S9 行 / §6(5)；契约 §5；CW-20261218-04 §3.2 列契约。
性质：只读收集 + 复制（不覆盖）+ SHA256 登记；不改动任何上游产物、不跑统计。
"""
import argparse
import hashlib
import json
import os
import shutil

from f1c_common import (add_common_args, fail, need_param, resolve, run_main)

HERE = os.path.dirname(os.path.abspath(__file__))

DELIVERABLES = [
    's2_run_manifest.json', 's2_preflight_report.tsv', 'qc_table.tsv',
    'dna_family_matrix.tsv', 'rna_family_matrix.tsv', 'rna_read_assignments.tsv',
    'housekeeping_rna_signal.tsv', 'd90_by_family.tsv', 'saturation_curve.tsv',
    'assessability_matrix.tsv', 'estimators.tsv', 'stratified_report.tsv',
    'failure_list.tsv', 'permutation_null.tsv', 'permutation_summary.tsv',
    's3/s3_control_report.tsv',
]
DOCS = [
    ('../s2/s2_params.env', 's2_params.env'),
    ('../s2/s2_seed.env', 's2_seed.env'),
    ('../s2/S2_输入契约_v0.1_20261209.md', 'S2_输入契约_v0.1_20261209.md'),
    ('../F1_预注册口径冻结与数据契约补登记_20261218.md', 'F1_预注册口径冻结与数据契约补登记_20261218.md'),
]


def sha(path):
    h = hashlib.sha256()
    with open(path, 'rb') as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b''):
            h.update(chunk)
    return h.hexdigest()


def main():
    ap = argparse.ArgumentParser()
    add_common_args(ap)
    a = ap.parse_args()
    p, out, manifest = resolve(a, HERE)
    base = need_param(p, 'F1C_BASE')
    hmm = os.path.join(base, 's0', 'hmm_v0.1_manifest.json')

    missing = [f for f in DELIVERABLES if not os.path.isfile(os.path.join(out, f))]
    if not os.path.isfile(hmm):
        missing.append(hmm)
    if missing:
        fail('S9 prerequisites missing (no partial pack written):\n  ' + '\n  '.join(missing))

    with open(os.path.join(out, 's2_run_manifest.json'), encoding='utf-8') as fh:
        run_m = json.load(fh)
    seed = str(run_m.get('random_seed', 'UNSET'))
    if seed.startswith('UNSET'):
        fail('random_seed UNSET; reproduction pack cannot claim reproducibility')

    pack = os.path.join(out, 'repro_pack')
    os.makedirs(pack, exist_ok=True)
    entries = []
    for rel in DELIVERABLES:
        src, dst = os.path.join(out, rel), os.path.join(pack, rel.replace('/', '_'))
        if not os.path.exists(dst):
            shutil.copy2(src, dst)
        entries.append((rel, sha(src)))
    for rel, name in DOCS:
        src = os.path.normpath(os.path.join(HERE, rel))
        if not os.path.isfile(src):
            fail(f'pack document missing: {src}')
        dst = os.path.join(pack, name)
        if not os.path.exists(dst):
            shutil.copy2(src, dst)
        entries.append((name, sha(src)))
    entries.append(('s0/hmm_v0.1_manifest.json', sha(hmm)))
    for f in sorted(os.listdir(HERE)):
        if f.endswith(('.py', '.sh')):
            src, dst = os.path.join(HERE, f), os.path.join(pack, 'scripts', f)
            os.makedirs(os.path.dirname(dst), exist_ok=True)
            if not os.path.exists(dst):
                shutil.copy2(src, dst)
            entries.append((f'scripts/{f}', sha(src)))

    with open(os.path.join(pack, 'deliverables.sha256'), 'w', encoding='utf-8') as fh:
        for rel, h in entries:
            fh.write(f'{h}  {rel}\n')
    with open(os.path.join(pack, 'pack_manifest.json'), 'w', encoding='utf-8') as fh:
        json.dump({
            'stage': 'S9', 'generated_utc': run_m.get('generated_utc', 'NA'),
            'random_seed': seed, 'random_seed_source': run_m.get('random_seed_source', 'NA'),
            'params_sha256': run_m.get('params_sha256', 'NA'),
            'n_files': len(entries),
            'contract': 'S2_输入契约_v0.1_20261209.md §17',
            'frozen_interfaces': 'CW-20261218-04 §3.2/§3.3',
            'note': 'read-only collection; upstream deliverables are never modified',
        }, fh, ensure_ascii=False, indent=2)
    print(f'S9 PACK DONE -> {pack} ({len(entries)} files, seed={seed})')


if __name__ == '__main__':
    run_main(main)
