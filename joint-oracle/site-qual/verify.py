#!/usr/bin/env python3
"""Pure synthetic, fixed-GATK AF component and full GenotypeGVCFs comparison."""
import argparse
import hashlib
import json
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / 'joint-oracle'))
from run import META, HASH

p = argparse.ArgumentParser()
p.add_argument('--out', required=True, type=Path)
args = p.parse_args()
out = args.out.resolve()
out.mkdir(parents=True, exist_ok=False)
jar = ROOT / 'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar'
assert hashlib.sha256(jar.read_bytes()).hexdigest() == HASH
exe = ROOT / 'target/debug/examples/site_qual_dev'

def run(cmd, name, env=None):
    r = subprocess.run(list(map(str, cmd)), cwd=out, env=env, capture_output=True, text=True, timeout=120)
    (out / (name + '.stdout')).write_text(r.stdout)
    (out / (name + '.stderr')).write_text(r.stderr)
    assert r.returncode == 0, (name, r.stderr[-3000:])
    return r.stdout

seq = 'A' * 100
(out/'ref.fa').write_text('>ctg\n'+seq+'\n')
(out/'ref.fa.fai').write_text('ctg\t100\t5\t100\t101\n')
(out/'ref.dict').write_text('@HD\tVN:1.6\n@SQ\tSN:ctg\tLN:100\n')
states = [
    ('missing', './.', 'missing'),
    ('zero', './.:0,0,0:0:0:0,0,0,0,0,0', '0:0,0,0,0,0,0'),
    ('flat', './.:12,0,0:12:0:0,0,0,0,0,0', '12:0,0,0,0,0,0'),
    ('reference', './.:12,0,0:12:30:0,30,300,30,300,300', '12:0,30,300,30,300,300'),
]
cases = []
rows = []
for pl in [37, 38, 39]:
    for state, value, evidence in states:
        pos = len(rows)+1
        a = f'12:{pl},0,80,90,100,120'
        rows.append(f'ctg\t{pos}\t.\tA\tT,<NON_REF>\t.\t.\t.\tGT:AD:DP:GQ:PL\t./.:6,6,0:12:{pl}:{pl},0,80,90,100,120\t{value}')
        cases.append(dict(pos=pos, alt_pl=pl, second_state=state, evidence=[a,evidence]))
vcf = out/'input.g.vcf'
vcf.write_text(META+'A\tB\n'+'\n'.join(rows)+'\n')
run(['java','-XX:-UsePerfData','-m','jdk.compiler/com.sun.tools.javac.Main','-proc:none','-cp',jar,'-d',out,ROOT/'joint-oracle/site-qual/AfProbe.java'], 'compile')
probe = run(['java','-XX:-UsePerfData','-cp',str(out)+':'+str(jar),'AfProbe',vcf], 'probe')
original = {int(x[0]): [float(v) for v in x[1:]] for x in map(str.split, probe.splitlines())}
for label, flags in [('default', []), ('zero', ['--standard-min-confidence-threshold-for-calling','0'])]:
    run(['java','-XX:-UsePerfData','-Xmx512m','-jar',jar,'GenotypeGVCFs','-R',out/'ref.fa','-V',vcf,'-O',out/(label+'.vcf'),*flags], label)

def records(label):
    return {int(f[1]):f for line in (out/(label+'.vcf')).read_text().splitlines() if not line.startswith('#') for f in [line.split('\t')]}
all_rows, default = records('zero'), records('default')
assert len(all_rows) == 12
for c in cases:
    raw = run([exe,*c['evidence']], 'rust-'+str(c['pos']), {'PATH':''}).split()
    qual, snp_qual = map(float, raw[:2])
    af, projected, original_snp = original[c['pos']]
    # Numerical diagnostic precision is recorded; VCF QUAL strings and emission
    # decisions below must match exactly, with no threshold tolerance.
    assert qual == af, (c, qual, af)
    assert snp_qual == original_snp, (c,snp_qual,original_snp)
    row = all_rows[c['pos']]
    assert f'{qual:.2f}' == row[5], (c, qual, row)
    emitted = qual >= 30 and snp_qual >= 30
    assert emitted == (c['pos'] in default), (c, qual, snp_qual)
    assert row[6] == '.', row
    if emitted:
        assert default[c['pos']] == row
    c.update(rust_qual=qual, original_af_qual=af, prematurely_projected_af_qual=projected,
             snp_qual=snp_qual, original_snp_qual=original_snp, iterations=int(raw[2]), qual=row[5], filter=row[6],
             default_emitted=emitted, output_format=row[8], output_samples=row[9:])
# Verify state distinctions, not merely rounded QUAL.
assert cases[4]['rust_qual'] != cases[5]['rust_qual']
assert cases[5]['rust_qual'] == cases[6]['rust_qual']
assert cases[5]['output_samples'][1] != cases[6]['output_samples'][1]
assert cases[4]['default_emitted'] and not cases[7]['default_emitted']
negative = [('missing','missing'),('12:1,1,1,1,1,1','missing'),('12:0,0,0','missing'),('1000001:0,1,2,3,4,5','missing')]
for pair in negative:
    r = subprocess.run([exe,*pair],env={'PATH':''},capture_output=True,text=True,timeout=10)
    assert r.returncode==2 and r.stdout=='', (pair,r)
report = dict(gatk='4.7.0.0', jar_sha256=HASH, input_sha256=hashlib.sha256(vcf.read_bytes()).hexdigest(),
              synthetic_only=True, cases=cases, invalid_inputs_rejected=len(negative),
              max_component_absolute_error=max(abs(c['rust_qual']-c['original_af_qual']) for c in cases),
              exact_vcf_qual_and_emission=True, default_emitted=len(default),
              scope='Two diploid samples, one real SNP plus NON_REF. Component is not a joint caller.')
(out/'verification.json').write_text(json.dumps(report,indent=2)+'\n')
print(f"12 exact VCF QUAL/filter comparisons; {len(default)} default emissions; 4 invalid inputs rejected")
