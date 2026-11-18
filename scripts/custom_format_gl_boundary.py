#!/usr/bin/env python3
"""Legacy GL decoding preserves custom extraction and derives PL."""
import hashlib,json,pathlib,subprocess
root=pathlib.Path(__file__).resolve().parents[1];w=root/'tests/work/custom-format-gl';w.mkdir(parents=True,exist_ok=True);jar=root/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar'
assert hashlib.file_digest(jar.open('rb'),'sha256').hexdigest()==json.loads((root/'docs/upstream-lock.json').read_text())['local_jar_sha256']
p=w/'input.vcf';p.write_text('##fileformat=VCFv4.2\n##FORMAT=<ID=GT,Number=1,Type=String,Description="GT">\n##FORMAT=<ID=GL,Number=G,Type=Float,Description="likelihood">\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts\n1\t1\t.\tA\tC\t.\tPASS\t.\tGT:GL:X\t0/1:-1,-0.1,-2:tag\n')
b=subprocess.run([str(root/'scripts/cargo-local'),'build','--locked','--message-format=json'],cwd=root,capture_output=True,text=True,check=True);binary=next(json.loads(l)['executable'] for l in b.stdout.splitlines() if json.loads(l).get('executable'));report=[]
for field,expected in [('X','s.X\ntag\n'),('PL','s.PL\n9,0,19\n')]:
 rows=[]
 for engine,cmd in [('gatk',['java','-XX:-UsePerfData','-jar',str(jar)]),('rust',[binary])]:
  out=w/(field+'.'+engine);out.write_bytes(b'old\n');r=subprocess.run(cmd+['VariantsToTable','-V',str(p),'-O',str(out),'-GF',field],capture_output=True,timeout=60);rows.append(dict(engine=engine,exit=r.returncode,stdout=r.stdout.decode(),output=out.read_text()))
 good=rows[0]['exit']==0 and rows[0]['output']==expected and rows[1]['exit']==0 and rows[1]['output']==expected and all(not x['stdout'] for x in rows);report.append(dict(field=field,results=rows,classification='exact',**{'pass':good}));print(field,good,flush=True)
(root/'docs/custom-format-gl-boundary-results.json').write_text(json.dumps(report,indent=2)+'\n');assert all(x['pass'] for x in report)
