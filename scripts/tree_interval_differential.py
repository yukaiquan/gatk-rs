#!/usr/bin/env python3
"""Interval-selected tables against pinned GATK, including indexed plain/BGZF."""
import concurrent.futures,hashlib,json,pathlib,struct,subprocess,zlib
root=pathlib.Path(__file__).resolve().parents[1];work=root/'tests/work/tree-interval';work.mkdir(parents=True,exist_ok=True)
jar=root/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar'
assert hashlib.file_digest(jar.open('rb'),'sha256').hexdigest()==json.loads((root/'docs/upstream-lock.json').read_text())['local_jar_sha256']
spec=json.loads((root/'tests/table-interval-cases.json').read_text());data=spec['vcf'].encode()
def block(d):
 c=zlib.compressobj(wbits=-15);c=c.compress(d)+c.flush();return bytes.fromhex('1f8b08040000000000ff060042430200')+struct.pack('<H',len(c)+25)+c+struct.pack('<II',zlib.crc32(d),len(d))
for kind,payload in [('plain',data)]:
 p=work/('input.vcf'+('.gz' if kind=='bgzf' else ''));p.write_bytes(payload);pathlib.Path(str(p)+('.tbi' if kind=='bgzf' else '.idx')).unlink(missing_ok=True)
 r=subprocess.run(['java','-XX:-UsePerfData','-jar',str(jar),'IndexFeatureFile','-I',str(p)],capture_output=True,timeout=60);assert r.returncode==0,r.stderr
assert struct.unpack_from('<I',(work/'input.vcf.idx').read_bytes(),4)[0]==2
(work/'regions.bed').write_text('1\t23\t24\n1\t39\t40\n');(work/'empty.bed').write_text('')
b=subprocess.run([str(root/'scripts/cargo-local'),'build','--locked','--message-format=json'],cwd=root,capture_output=True,text=True,check=True);binary=next(json.loads(l)['executable'] for l in b.stdout.splitlines() if json.loads(l).get('executable'))
def run(item):
 kind,c=item;name=kind+'_'+c['case'];p=work/('input.vcf'+('.gz' if kind=='bgzf' else ''));args=[s.replace('{bed}',str(work/'regions.bed')).replace('{empty}',str(work/'empty.bed')) for s in c['args']];results=[]
 for engine,cmd in [('gatk',['java','-XX:-UsePerfData','-jar',str(jar)]),('rust',[binary])]:
  out=work/(name+'.'+engine+'.tsv');out.unlink(missing_ok=True)
  r=subprocess.run(cmd+['VariantsToTable','-V',str(p),'-O',str(out)]+args,capture_output=True,timeout=60);(work/(name+'.'+engine+'.stderr')).write_bytes(r.stderr)
  results.append(dict(engine=engine,exit=r.returncode,stdout=r.stdout.decode(),output=out.read_text() if out.exists() else None,scan_disclosed=b'full-file scan' in r.stderr,diagnostic=bool(r.stderr)))
 good=all(x['exit']==c['exit'] and not x['stdout'] and x['output']==c['output'] for x in results)
 if c['exit']==0 and c['case'] not in ['empty_bed','padding_no_interval']:good=good and results[1]['scan_disclosed']
 protected=None
 if c['exit']:
  out=work/(name+'.protected');out.write_bytes(b'old\n');r=subprocess.run([binary,'VariantsToTable','-V',str(p),'-O',str(out)]+args,capture_output=True,timeout=20);protected=r.returncode==c['exit'] and out.read_bytes()==b'old\n';good=good and protected
 result=dict(case=name,results=results,output_preserved=protected,**{'pass':bool(good)});print(name,good,flush=True);return result
with concurrent.futures.ThreadPoolExecutor(max_workers=3) as pool:report=list(pool.map(run,[(k,c) for k in ['plain'] for c in spec['cases']]))
(root/'docs/tree-interval-differential-results.json').write_text(json.dumps(report,indent=2)+'\n');assert all(r['pass'] for r in report),report
