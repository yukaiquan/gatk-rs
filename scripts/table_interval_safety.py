#!/usr/bin/env python3
"""Missing/damaged indices and actual scan-vs-seek divergence on outside corruption.
Run table_interval_differential.py first to create pinned-oracle indices.
"""
import hashlib,json,pathlib,subprocess
root=pathlib.Path(__file__).resolve().parents[1];work=root/'tests/work/table-interval';jar=root/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar'
assert hashlib.file_digest(jar.open('rb'),'sha256').hexdigest()==json.loads((root/'docs/upstream-lock.json').read_text())['local_jar_sha256']
b=subprocess.run([str(root/'scripts/cargo-local'),'build','--locked','--message-format=json'],cwd=root,capture_output=True,text=True,check=True);binary=next(json.loads(l)['executable'] for l in b.stdout.splitlines() if json.loads(l).get('executable'))
report=[]
for kind in ['plain','bgzf']:
 suffix='.vcf'+('.gz' if kind=='bgzf' else '');index='.tbi' if kind=='bgzf' else '.idx';seed=work/('input'+suffix)
 for mode,code in [('missing',2),('damaged',3)]+([('dynamic',0)] if kind=='plain' else []):
  name=kind+'_'+mode;p=work/(name+suffix);p.write_bytes(seed.read_bytes());ip=pathlib.Path(str(p)+index);ip.unlink(missing_ok=True)
  if mode=='damaged':ip.write_bytes(b'bad index')
  if mode=='dynamic':ip.write_bytes((work/'dynamic.idx').read_bytes())
  results=[]
  for engine,cmd in [('gatk',['java','-XX:-UsePerfData','-jar',str(jar)]),('rust',[binary])]:
   out=work/(name+'.'+engine+'.protected');out.write_bytes(b'old\n')
   r=subprocess.run(cmd+['VariantsToTable','-V',str(p),'-O',str(out),'-F','POS','-L','2'],capture_output=True,timeout=60)
   results.append(dict(engine=engine,exit=r.returncode,stdout=r.stdout.decode(),output=out.read_text(),diagnostic=bool(r.stderr)))
  good=all(x['exit']==(0 if mode=='dynamic' and x['engine']=='gatk' else code) and not x['stdout'] and x['diagnostic'] for x in results) and results[1]['output']==('POS\n10\n' if mode=='dynamic' else 'old\n')
  if mode=='dynamic':good=good and results[0]['output']=='POS\n10\n'
  report.append(dict(case=name,results=results,**{'pass':good}));print(name,good,flush=True)
# Same-size mutation in an unselected contig: index metadata cannot establish integrity.
p=work/'outside.vcf';p.write_bytes((work/'input.vcf').read_bytes().replace(b'1\t10\t.\tA\tC',b'1\t10\t.\tZ\tC'));pathlib.Path(str(p)+'.idx').write_bytes((work/'input.vcf.idx').read_bytes());results=[]
for engine,cmd in [('gatk',['java','-XX:-UsePerfData','-jar',str(jar)]),('rust',[binary])]:
 out=work/('outside.'+engine+'.protected');out.write_bytes(b'old\n');r=subprocess.run(cmd+['VariantsToTable','-V',str(p),'-O',str(out),'-F','POS','-L','2'],capture_output=True,timeout=60);(work/('outside.'+engine+'.stderr')).write_bytes(r.stderr);results.append(dict(engine=engine,exit=r.returncode,stdout=r.stdout.decode(),output=out.read_text()))
good=results[0]['exit']==0 and results[0]['output']=='POS\n10\n' and results[1]['exit']==3 and results[1]['output']=='old\n' and all(not x['stdout'] for x in results) and b'invalid REF allele' in r.stderr
report.append(dict(case='outside_corruption_scan_difference',results=results,**{'pass':good}));print('outside_corruption_scan_difference',good,flush=True)
(root/'docs/table-interval-safety-results.json').write_text(json.dumps(report,indent=2)+'\n');assert all(r['pass'] for r in report),report
