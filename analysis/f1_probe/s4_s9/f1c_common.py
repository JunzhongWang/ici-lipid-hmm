#!/usr/bin/env python3
"""F1-C S6–S9 共用实现层工具（本地草稿，未上传云端、未执行）。

依据：CW-20261218-04《预注册口径冻结与数据契约补登记》§3。
职责：参数快照读取、TSV 列结构严格校验、原子写盘、确定性抽样。
纪律：不硬编码任何预注册数值、阈值、路径；全部从 s2_params.env 读取。
"""
import csv
import hashlib
import math
import os
import shlex
import sys


class Abort(Exception):
    pass


def fail(msg):
    raise Abort(msg)


def load_params(path):
    """解析 s2_params.env：KEY=VALUE，允许引号与行内 # 注释；不做 shell 展开。"""
    out = {}
    with open(path, encoding='utf-8') as fh:
        for ln, line in enumerate(fh, 1):
            s = line.split('#', 1)[0].strip()
            if not s:
                continue
            try:
                parts = shlex.split(s, comments=False, posix=True)
            except ValueError as e:
                fail(f'{path}:{ln} unparsable: {e}')
            for tok in parts:
                if '=' not in tok:
                    fail(f'{path}:{ln} not KEY=VALUE: {tok!r}')
                k, v = tok.split('=', 1)
                if k in out:
                    fail(f'{path}:{ln} duplicate key {k}')
                out[k] = v
    return out


def need_param(p, key):
    if key not in p or p[key] == '':
        fail(f'parameter missing or empty in params snapshot: {key}')
    return p[key]


def read_tsv(path, expected_cols=None):
    """严格列校验；返回 (cols, list[dict])。空文件/表头不符 -> Abort。"""
    if not os.path.isfile(path):
        fail(f'prerequisite missing: {path}')
    with open(path, newline='', encoding='utf-8') as fh:
        r = csv.DictReader(fh, delimiter='\t')
        cols = r.fieldnames
        if cols is None:
            fail(f'empty TSV (no header): {path}')
        if expected_cols is not None and cols != list(expected_cols):
            fail(f'column contract mismatch in {path}\n  expected: {expected_cols}\n  got:      {cols}')
        rows = [dict(row) for row in r]
    return cols, rows


def write_tsv(path, cols, rows):
    """原子写：临时文件 -> os.replace；不会留下半截产物。"""
    os.makedirs(os.path.dirname(os.path.abspath(path)) or '.', exist_ok=True)
    tmp = path + '.tmp'
    with open(tmp, 'w', newline='', encoding='utf-8') as fh:
        w = csv.DictWriter(fh, fieldnames=list(cols), delimiter='\t',
                           lineterminator='\n', extrasaction='raise')
        w.writeheader()
        for row in rows:
            w.writerow({c: row.get(c, 'NA') for c in cols})
    os.replace(tmp, path)


def as_int(x, where):
    try:
        return int(str(x).strip())
    except (ValueError, TypeError):
        fail(f'not an integer in {where}: {x!r}')


def as_float(x, where):
    try:
        return float(str(x).strip())
    except (ValueError, TypeError):
        fail(f'not numeric in {where}: {x!r}')


def is_na(x):
    return x is None or str(x).strip() in ('', 'NA')


def fmt6(x):
    return 'NA' if is_na(x) else f'{float(x):.6f}'


def median(vals):
    v = sorted(vals)
    n = len(v)
    if n == 0:
        return None
    return v[n // 2] if n % 2 else (v[n // 2 - 1] + v[n // 2]) / 2


def deterministic_u(seed, read_id):
    """A1 实现：SHA256(seed:read_id) 前 8 字节 / 2^64 -> [0,1) 确定性均匀数。

    不依赖任何 RNG 库版本，跨机器/跨 Python 版本可复现；种子取自定案 s2_seed.env。
    """
    h = hashlib.sha256(f'{seed}:{read_id}'.encode('utf-8')).digest()
    return int.from_bytes(h[:8], 'big') / 2 ** 64


def sample_run_map(manifest_path):
    """唯一映射来源：f1c_fastq_manifest.tsv 的 RNA-Seq 行；返回 {run: sample_alias}。"""
    if not os.path.isfile(manifest_path):
        fail(f'prerequisite missing: {manifest_path}')
    cols, rows = read_tsv(manifest_path)
    for c in ('sample_alias', 'library_strategy', 'run_accession'):
        if c not in cols:
            fail(f'manifest missing required column {c}: {manifest_path}')
    m = {}
    for r in rows:
        if r['library_strategy'] == 'RNA-Seq':
            run, alias = r['run_accession'], r['sample_alias']
            if run in m and m[run] != alias:
                fail(f'conflicting sample_alias for run {run}: {m[run]} vs {alias}')
            m[run] = alias
    if not m:
        fail(f'no RNA-Seq rows in {manifest_path}')
    return m


def family_source(hmm_manifest):
    """从 HMM_MANIFEST (source, filename, sha256) 得 {family: '88'|'27'}；不可读返回空 dict。"""
    out = {}
    if not hmm_manifest or not os.path.isfile(hmm_manifest):
        return out
    with open(hmm_manifest, encoding='utf-8') as fh:
        for line in fh:
            f = line.rstrip('\n').split('\t')
            if len(f) >= 2 and f[0] in ('88', '27'):
                out[f[1].removesuffix('.hmm')] = f[0]
    return out


def add_common_args(ap):
    ap.add_argument('--params', default=None, help='path to s2_params.env snapshot')
    ap.add_argument('--out', default=None, help='output dir (default F1C_S2_OUT from params)')
    ap.add_argument('--manifest', default=None, help='f1c_fastq_manifest.tsv path')
    return ap


def resolve(args, here):
    p = load_params(args.params or os.path.join(here, '..', 's2', 's2_params.env'))
    out = args.out or need_param(p, 'F1C_S2_OUT')
    manifest = args.manifest or need_param(p, 'FASTQ_MANIFEST')
    return p, out, manifest


def run_main(main):
    try:
        main()
    except Abort as e:
        print(f'ABORT: {e}', file=sys.stderr)
        sys.exit(1)
