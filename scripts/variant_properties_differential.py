#!/usr/bin/env python3
"""Derived-property matrix frozen from pinned-oracle probes; compares bytes/status and error evidence."""
import concurrent.futures,hashlib,json,pathlib,subprocess
root=pathlib.Path(__file__).resolve().parents[1];work=root/'tests/work/variant-properties';work.mkdir(parents=True,exist_ok=True)
jar=root/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar'
assert hashlib.file_digest(jar.open('rb'),'sha256').hexdigest()==json.loads((root/'docs/upstream-lock.json').read_text())['local_jar_sha256']
b=subprocess.run([str(root/'scripts/cargo-local'),'build','--locked','--message-format=json'],cwd=root,capture_output=True,text=True,check=True)
binary=next(json.loads(l)['executable'] for l in b.stdout.splitlines() if json.loads(l).get('executable'))
def run(c):
 name=c['case'];source=work/(name+'.vcf');source.write_bytes(c['vcf'].encode());results=[]
 for engine,cmd in [('gatk',['java','-XX:-UsePerfData','-jar',str(jar)]),('rust',[binary])]:
  out=work/(name+'.'+engine+'.tsv');out.unlink(missing_ok=True)
  r=subprocess.run(cmd+['VariantsToTable','-V',str(source),'-O',str(out)]+c['args'],capture_output=True,timeout=60)
  (work/(name+'.'+engine+'.stderr')).write_bytes(r.stderr)
  diagnostic=next((l for l in r.stderr.decode(errors='replace').splitlines() if l.startswith('ERROR:') or 'Exception' in l or 'A USER ERROR' in l),None) if r.returncode else None
  results.append({'engine':engine,'exit':r.returncode,'stdout':r.stdout.decode(),'output':out.read_bytes().decode() if out.exists() else None,'error':diagnostic})
 good=all(r['exit']==c['exit'] and r['stdout']=='' and (not c['exit'] or r['error']) for r in results)
 good=good and results[0]['output']==c['output'] and results[1]['output']==(c['output'] if not c['exit'] else None)
 protected=None
 if c['exit']:
  out=work/(name+'.protected');out.write_bytes(b'previous\n')
  r=subprocess.run([binary,'VariantsToTable','-V',str(source),'-O',str(out)]+c['args'],capture_output=True,timeout=30)
  protected=r.returncode==c['exit'] and not r.stdout and out.read_bytes()==b'previous\n';good=good and protected
 row={'case':name,'results':results,'output_preserved':protected,'classification':'exact' if not c['exit'] else 'same_exit_preserved_output_difference','pass':bool(good)}
 print(name,row['pass'],flush=True);return row
with concurrent.futures.ThreadPoolExecutor(max_workers=3) as pool:report=list(pool.map(run,json.loads((root/'tests/variant-properties-cases.json').read_text())))
(root/'docs/variant-properties-differential-results.json').write_text(json.dumps(report,indent=2)+'\n');assert all(r['pass'] for r in report),report
