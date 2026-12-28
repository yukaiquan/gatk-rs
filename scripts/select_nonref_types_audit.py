#!/usr/bin/env python3
"""Synthetic actual-command differential for NON_REF type selection."""
import argparse
from lifted_limit import same_as_gatk
import concurrent.futures
import gzip
import hashlib
import json
import pathlib
import subprocess

ROOT = pathlib.Path(__file__).resolve().parents[1]
p = argparse.ArgumentParser()
p.add_argument('--out', type=pathlib.Path, required=True)
p.add_argument('--reuse', type=pathlib.Path)
p.add_argument('--oracle-only', action='store_true')
a = p.parse_args()
out = a.out.resolve()
out.mkdir(parents=True, exist_ok=False)
jar = ROOT / 'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar'
jar_hash = hashlib.sha256(jar.read_bytes()).hexdigest()
assert jar_hash == json.loads((ROOT / 'docs/upstream-lock.json').read_text())['local_jar_sha256']
exe = ROOT / 'target/debug/gatkrs'
flags = ['-OVI', 'false', '--add-output-vcf-command-line', 'false']
header = '''##fileformat=VCFv4.2
##contig=<ID=chr1,length=1000>
##FILTER=<ID=q,Description="Synthetic filter">
##INFO=<ID=AC,Number=A,Type=Integer,Description="Allele count">
##INFO=<ID=AF,Number=A,Type=Float,Description="Allele frequency">
##INFO=<ID=AN,Number=1,Type=Integer,Description="Allele number">
##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
'''
alleles = [('A','C'),('A','C,<NON_REF>'),('A','<NON_REF>,C'),('A','<NON_REF>'),('A','.'),('AC','GT,<NON_REF>'),('A','AT,<NON_REF>'),('AC','A,<NON_REF>'),('A','C,AT,<NON_REF>'),('A','C,<DEL>'),('A','<DEL>,<NON_REF>'),('A','*,<NON_REF>'),('A','C,<*>'),('A','<*>'),('A','<NON_REF>,<*>')]
inputs = {}
for sampled in (False, True):
    label = 'samples' if sampled else 'sites'
    lines = [header.rstrip(), '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO' + ('\tFORMAT\ta\tb' if sampled else '')]
    for i, (ref, alt) in enumerate(alleles):
        count = len(alt.split(','))
        info = '.' if alt == '.' else 'AC=' + ','.join(['1'] + ['0'] * (count-1)) + ';AF=' + ','.join(['0.250'] + ['0.00'] * (count-1)) + ';AN=4'
        row = f'chr1\t{10*i+1}\tv{i}\t{ref}\t{alt}\t30\t' + ('q' if i == 2 else 'PASS') + '\t' + info
        lines.append(row + ('\tGT\t0/0\t' + ('0/0' if alt == '.' else '0/1') if sampled else ''))
    inputs[label] = out / (label + '.vcf')
    inputs[label].write_text('\n'.join(lines) + '\n')
profiles = [('default-snp', ['-select-type','SNP']), ('false-snp',['-select-type','SNP','--ignore-non-ref-in-types','false'])]
for kind in ('SNP','MNP','INDEL','MIXED','SYMBOLIC','NO_VARIATION'):
    profiles.append(('ignore-'+kind, ['-select-type',kind,'--ignore-non-ref-in-types','true']))
profiles += [('bare',['--ignore-non-ref-in-types','-select-type','SNP']),('all',['--ignore-non-ref-in-types']),('exclude',['--ignore-non-ref-in-types','-xl-select-type','SNP']),('biallelic',['--ignore-non-ref-in-types','-select-type','SNP','--restrict-alleles-to','BIALLELIC']),('multiallelic',['--ignore-non-ref-in-types','-select-type','SNP','--restrict-alleles-to','MULTIALLELIC']),('max0',['--ignore-non-ref-in-types','-select-type','SNP','--max-indel-size','0']),('filtered',['--ignore-non-ref-in-types','-select-type','SNP','--exclude-filtered']),('empty-types',sum((['-xl-select-type',k] for k in ('SNP','MNP','INDEL','MIXED','SYMBOLIC','NO_VARIATION')),['--ignore-non-ref-in-types']))]
prior = json.loads((a.reuse / 'results.json').read_text()) if a.reuse else None
if prior:
    assert prior['jar_sha256'] == jar_hash

def lines(path):
    text = gzip.decompress(path.read_bytes()).decode() if path.name.endswith('.gz') else path.read_text()
    return text.splitlines()

def job(item):
    label, (name, args) = item
    key = label + '-' + name
    source = inputs[label]
    digest = hashlib.sha256(source.read_bytes()).hexdigest()
    if prior:
        saved = next(c for c in prior['cases'] if c['case'] == key)
        assert saved['input_sha256'] == digest and saved['args'] == args
        code, oracle = saved['original_exit'], saved['original']
    else:
        dest = out / (key + '.java.vcf')
        q = subprocess.run(['java','-XX:-UsePerfData','-Xmx512m','-jar',str(jar),'SelectVariants','-V',str(source),'-O',str(dest),*flags,*args],capture_output=True,text=True,timeout=120)
        (out / (key+'.stderr')).write_text(q.stderr)
        code, oracle = q.returncode, [x for x in lines(dest) if not x.startswith('#')] if q.returncode == 0 else []
    results = []
    for suffix in (['.vcf'] if a.oracle_only else ['.vcf','.vcf.gz']):
        dest = out / (key+'.rust'+suffix)
        q = subprocess.run([str(exe),'SelectVariants','-V',str(source),'-O',str(dest),*flags,*args],env={'PATH':''},capture_output=True,text=True)
        actual = [x for x in lines(dest) if not x.startswith('#')] if q.returncode == 0 else []
        if q.returncode == 0 and (out / (key + '.java.vcf')).exists():
            assert [x for x in lines(dest) if x.startswith('#')] == [x for x in lines(out / (key + '.java.vcf')) if x.startswith('#')]
        results.append({'suffix':suffix,'exit':q.returncode,'rows':actual,'error':q.stderr.strip(),'match':code == q.returncode == 0 and actual == oracle})
    return {'case':key,'args':args,'input_sha256':digest,'original_exit':code,'original':oracle,'rust':results}

with concurrent.futures.ThreadPoolExecutor(max_workers=3) as pool:
    cases = list(pool.map(job, [(label, profile) for label in inputs for profile in profiles]))
report = {'jar_sha256':jar_hash,'cases':cases}
(out / 'results.json').write_text(json.dumps(report,indent=2)+'\n')
print([(c['case'],c['original_exit'],all(r['match'] for r in c['rust'])) for c in cases],flush=True)
if not a.oracle_only:
    assert all(r['match'] for c in cases for r in c['rust'])
    guards = []
    def snapshot():
        return {str(f):hashlib.sha256(f.read_bytes()).hexdigest() for f in out.iterdir() if f.is_file()}
    def reject(name, source, dest, args):
        before = snapshot()
        q = subprocess.run([str(exe),'SelectVariants','-V',str(source),'-O',str(dest),*flags,*args],env={'PATH':''},capture_output=True,text=True)
        if q.returncode == 0:
            same_as_gatk(jar, q.args, dest)
        else:
            assert snapshot() == before, (name, q.stderr)
        guards.append({'case':name,'exit':q.returncode,'error':q.stderr.strip()})
    for name, args in [('invalid-bool',['--ignore-non-ref-in-types','maybe']),('duplicate',['--ignore-non-ref-in-types','true','--ignore-non-ref-in-types','false']),('sample-rewrite',['--ignore-non-ref-in-types','-sn','a'])]:
        dest = out / (name+'.vcf'); dest.write_text('preserve\n')
        reject(name, inputs['samples'], dest, args)
    bad = out / 'late-bad.vcf'; bad.write_text(inputs['sites'].read_text()+'chr1\t-1\tbad\tA\tC,<NON_REF>\t30\tPASS\t.\n')
    for suffix in ('.vcf','.vcf.gz'):
        for existing in (False,True):
            dest = out / f'late-{existing}{suffix}'
            if existing: dest.write_text('preserve\n')
            reject('late-'+str(existing)+suffix,bad,dest,['--ignore-non-ref-in-types','-select-type','SNP'])
    reject('same-path',inputs['sites'],inputs['sites'],['--ignore-non-ref-in-types'])
    dest = out / 'sidecar.vcf'; dest.write_text('preserve\n'); pathlib.Path(str(dest)+'.tbi').write_text('index\n')
    reject('sidecar',inputs['sites'],dest,['--ignore-non-ref-in-types'])
    assert not list(out.glob('.gatk-rust-vcf-*.tmp'))
    report.update(guards=guards,headers_as_gatk=True)
    (out / 'results.json').write_text(json.dumps(report,indent=2)+'\n')
    print('PASS',sum(len(c['rust']) for c in cases),'CLI comparisons',len(guards),'guards')
