#!/usr/bin/env python3
"""Offline black-box compatibility tests against the pinned official local JAR."""
import json, pathlib, subprocess, sys, hashlib
root = pathlib.Path(__file__).resolve().parents[1]
jar = root / "upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar"
lock = json.loads((root / "docs/upstream-lock.json").read_text())
assert hashlib.file_digest(jar.open('rb'), 'sha256').hexdigest() == lock['local_jar_sha256']
built = subprocess.run([str(root / 'scripts/cargo-local'), 'build', '--message-format=json'], cwd=root, capture_output=True, text=True, check=True)
binary = next(json.loads(l)['executable'] for l in built.stdout.splitlines() if json.loads(l).get('executable'))
work = root / 'tests/work'; work.mkdir(exist_ok=True)
h = '##fileformat=VCFv4.2\n##contig=<ID=1,length=1000000>\n##FILTER=<ID=LowQual,Description="Low quality">\n##INFO=<ID=END,Number=1,Type=Integer,Description="End">\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n'
def row(pos=1, alt='C', filt='PASS', info='.', ref='A'):
    return f'1\t{pos}\t.\t{ref}\t{alt}\t.\t{filt}\t{info}\n'
cases = {
 'empty': (h,0), 'snp': (h+row(),1),
 'filtered_multiallelic': (h+row(1,'C,G','LowQual')+row(2),2),
 'indel': (h+row(1,'AT')+row(2,'A',ref='AT'),2),
 'symbolic': (h+row(1,'<DEL>',info='END=10'),1),
 'gvcf_block': (h+row(1,'<NON_REF>',info='END=10'),1),
 'no_alt': (h+row(1,'.'),1), 'duplicate_records': (h+row()+row(),2),
 'crlf': ((h+row()).replace('\n','\r\n'),1),
 'no_final_newline': ((h+row()).rstrip('\n'),1),
 'sample': (h.rstrip('\n')+'\tFORMAT\tS1\n'+row().rstrip('\n')+'\tGT\t0/1\n',1),
 'many_records': (h+''.join(row(i) for i in range(1,10001)),10000),
 'invalid_position': (h+row('xyz'),None), 'missing_header': ('',None),
}
boundary_cases = json.loads((root/'tests/boundary-cases.json').read_text())
expected_codes = {c['name']: c['expected_exit'] for c in boundary_cases}
for c in boundary_cases:
    cases[c['name']] = (c['vcf'], c['expected_count'])
report=[]
for name,(content,expected) in cases.items():
    v=work/(name+'.vcf');v.write_bytes(content.encode())
    results=[]
    for engine,cmd in [('gatk',['java','-jar',str(jar)]),('rust',[binary])]:
        out=work/(name+'.'+engine+'.txt');out.unlink(missing_ok=True)
        args=['CountVariants','--variant',str(v),'--output',str(out)]
        r=subprocess.run(cmd+args,capture_output=True,timeout=60)
        (work/(name+'.'+engine+'.stderr')).write_bytes(r.stderr)
        results.append({'engine':engine,'exit':r.returncode,'stdout':r.stdout.decode(), 'output_hex':out.read_bytes().hex() if out.exists() else None})
    a,b=results
    ok=(a['exit']==b['exit'] and a['stdout']==b['stdout'])
    if expected is not None:
        ok=ok and a['exit']==0 and a['output_hex']==b['output_hex']==str(expected).encode().hex()
    else: ok=ok and a['exit']!=0
    ok = ok and a['output_hex'] == b['output_hex']
    if name in expected_codes: ok = ok and a['exit'] == expected_codes[name]
    report.append({'case':name,'pass':ok,'results':results})
    print(name, 'PASS' if ok else 'FAIL',flush=True)
# Command error return codes: exact diagnostics intentionally not compared.
for name,args in [('missing_argument',['CountVariants']),('unknown_option',['CountVariants','--does-not-exist']),('missing_file',['CountVariants','-V',str(work/'does-not-exist.vcf')])]:
    results=[]
    for cmd in [['java','-jar',str(jar)],[binary]]:
        r=subprocess.run(cmd+args,capture_output=True,timeout=60);results.append(r.returncode)
    ok=results[0]==results[1] and results[0]!=0
    report.append({'case':name,'pass':ok,'exit_codes':results}); print(name,'PASS' if ok else 'FAIL',flush=True)
(root/'docs/differential-results.json').write_text(json.dumps(report,indent=2))
sys.exit(0 if all(r['pass'] for r in report) else 1)
