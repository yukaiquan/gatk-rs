#!/usr/bin/env python3
"""Explicit local-header subset restrictions and preservation tests, not oracle parity."""
import json,pathlib,subprocess
root=pathlib.Path(__file__).resolve().parents[1];w=root/'tests/work/sample-map';w.mkdir(parents=True,exist_ok=True)
b=subprocess.run([str(root/'scripts/cargo-local'),'build','--locked','--message-format=json'],cwd=root,capture_output=True,text=True,check=True)
binary=next(json.loads(l)['executable'] for l in b.stdout.splitlines() if json.loads(l).get('executable'))
h='##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n'
v=w/'safe.vcf';v.write_text(h);large=w/'oversized-header.vcf';large.write_text('##fileformat=VCFv4.2\n##comment='+('x'*(8*1024*1024))+'\n'+h.splitlines()[-1]+'\n');new=w/'unsupported-version.vcf';new.write_text(h.replace('4.2','4.3'));bad=w/'invalid-utf8.vcf';bad.write_bytes(h.encode().replace(b'\tS\n',b'\t\xff\n'))
cases=[('header_limit',str(large)),('version_subset',str(new)),('uri_unsupported',v.as_uri()),('control_path','bad\tname.vcf'),('invalid_utf8',str(bad))]
report=[]
for name,source in cases:
 out=w/(name+'.protected');out.write_bytes(b'old\n');p=subprocess.run([binary,'MakeVcfSampleNameMap','-I',source,'-O',str(out)],capture_output=True,timeout=30)
 row={'case':name,'exit':p.returncode,'error':p.stderr.decode().strip(),'pass':p.returncode==3 and not p.stdout and bool(p.stderr) and out.read_bytes()==b'old\n'};report.append(row);print(name,row['pass'])
(root/'docs/sample-map-safety-results.json').write_text(json.dumps(report,indent=2)+'\n');assert all(r['pass'] for r in report)
