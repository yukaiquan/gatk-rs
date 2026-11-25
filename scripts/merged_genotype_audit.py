#!/usr/bin/env python3
"""Audit saved merged inputs against frozen pinned original rows; no Java/BAM generation.
Requires the synthetic core-tail-final fixtures from the previous acceptance run.
Missing fixtures fail: this script never regenerates them or downloads data.
"""
import argparse
import hashlib
import json
from pathlib import Path
import subprocess

R = Path(__file__).resolve().parents[1]
p = argparse.ArgumentParser(description=__doc__)
p.add_argument('--out', type=Path, required=True)
a = p.parse_args()
O = a.out.resolve()
O.mkdir(parents=True, exist_ok=False)
B = R / 'target/debug/examples/merged_genotype_dev'
REF = R / 'tests/work/core-acceptance-native/ref.fa'
manifest = json.loads((R / 'docs/core-gvcf-acceptance.json').read_text())
checks, guards = [], []

def rows(text):
    return [x for x in text.splitlines() if not x.startswith('#')]

def run(mode, source, dest):
    return subprocess.run([str(B), mode, str(REF), str(source), str(dest)],
                          env={'PATH': ''}, capture_output=True, text=True, timeout=30)

for case in manifest['cases']:
    for order in case['orders']:
        label = ''.join(map(str, order['order']))
        d = R / 'tests/work/core-tail-final' / case['case'] / ('order' + label)
        expected = order['original_final_rows']
        assert rows((d / 'original.vcf').read_text()) == expected
        for mode in ['original', 'rust']:
            source = d / (mode + '.g.vcf')
            sha = hashlib.sha256(source.read_bytes()).hexdigest()
            assert sha == order['merge'][mode + '_sha256'], source
            dest = O / (case['case'] + '-' + label + '-' + mode + '.vcf')
            q = run(mode, source, dest)
            assert q.returncode == 0, (source, q.stderr)
            assert rows(dest.read_text()) == expected, source
            before = dest.read_bytes()
            q = run(mode, source, dest)
            assert q.returncode == 2 and dest.read_bytes() == before
            checks.append({'case': case['case'], 'order': label, 'producer': mode,
                           'input_sha256': sha, 'complete_final_rows': len(expected),
                           'no_overwrite': True})

source = R / 'tests/work/core-tail-final/covered_reference/order01/original.g.vcf'
text = source.read_text()
lines = text.splitlines()
site = next(i for i, l in enumerate(lines) if not l.startswith('#') and ',<NON_REF>' in l)

def variant(field, value, sample=None):
    ls = lines.copy()
    f = ls[site].split('\t')
    if sample is None:
        f[field] = value
    else:
        s = f[sample].split(':')
        s[field] = value
        f[sample] = ':'.join(s)
    ls[site] = '\t'.join(f)
    return '\n'.join(ls) + '\n'

mutations = {
    'missing_schema': text.replace('##source=HaplotypeCaller\n', ''),
    'unknown_schema': text.replace('##source=HaplotypeCaller', '##source=unknown'),
    'duplicate_schema': text.replace('##source=HaplotypeCaller\n', '##source=HaplotypeCaller\n' * 2),
    'wrong_version': text.replace('Version="4.7.0.0"', 'Version="4.6.0.0"'),
    'duplicate_sample': text.replace('\tA\tB\n', '\tA\tA\n'),
    'unsorted_samples': text.replace('\tA\tB\n', '\tB\tA\n'),
    'late_bad_row': text + 'broken\n',
    'late_duplicate_row': text + lines[-1] + '\n',
    'missing_dp': variant(2, '.', 10),
    'missing_gq': variant(3, '.', 10),
    'missing_min_dp': variant(4, '.', 10),
    'missing_pl': variant(5, '.', 10),
    'pl_cardinality': variant(5, '0,72,1074', 10),
    'positive_flat_pl': variant(5, '0,0,0,0,0,0', 10),
    'zero_nonflat': variant(2, '0', 10),
    'bad_ad': variant(1, '12,11,0', 9),
    'bad_sb': variant(6, '12,0,11,0', 9),
    'wrong_ref': variant(3, 'A'),
    'extra_alt': variant(4, 'A,C,<NON_REF>'),
    'indel': variant(4, 'TA,<NON_REF>'),
    'extra_info': variant(7, lines[site].split('\t')[7] + ';UNKNOWN=1'),
    'missing_info': variant(7, '.'),
    'unknown_format': variant(8, 'GT:AD:DP:GQ:MIN_DP:PL:XX'),
    'typed_gt': variant(0, '0/0', 10),
    'depth_budget': variant(2, '201', 9),
    'oversize_line': text + 'x' * 65537 + '\n',
    'oversize_input': text + 'x' * (1 << 20),
}
for name, content in mutations.items():
    assert content != text, name
    d = O / name
    d.mkdir()
    bad = d / 'input.g.vcf'
    bad.write_text(content)
    dest = d / 'new.vcf'
    q = run('original', bad, dest)
    assert q.returncode == 2 and set(d.iterdir()) == {bad}, (name, q.stderr)
    dest.write_text('existing output\n')
    q = run('original', bad, dest)
    assert q.returncode == 2 and dest.read_text() == 'existing output\n'
    assert set(d.iterdir()) == {bad, dest}
    guards.append({'case': name, 'reject_clean': True, 'preserve_existing': True})
for name, mode, dest in [
    ('wrong_mode', 'rust', O / 'wrong.vcf'),
    ('unknown_mode', 'auto', O / 'auto.vcf'),
    ('gvcf_output', 'original', O / 'new.g.vcf'),
    ('missing_parent', 'original', O / 'absent' / 'new.vcf'),
    ('same_input', 'original', source),
]:
    before = source.read_bytes()
    q = run(mode, source, dest)
    assert q.returncode == 2 and source.read_bytes() == before, (name, q.stderr)
    assert dest == source or not dest.exists()
    guards.append({'case': name, 'reject_clean': True})
result = {'oracle': 'Frozen GATK 4.7.0.0 complete final data rows; no Java executed; headers intentionally differ.',
          'jar_sha256': manifest['jar_sha256'], 'runtime_PATH': '',
          'reference_sha256': hashlib.sha256(REF.read_bytes()).hexdigest(),
          'comparisons': checks, 'guards': guards}
(O / 'results.json').write_text(json.dumps(result, indent=2) + '\n')
print('PASS', len(checks), 'complete-row comparisons; preservation;', len(guards), 'guard cases')
