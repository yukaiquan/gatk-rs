#!/usr/bin/env python3
"""Frozen SAM-header cases against the hash-pinned GATK executable."""
import concurrent.futures,hashlib,json,pathlib,subprocess
root=pathlib.Path(__file__).resolve().parents[1];work=root/'tests/work/sam-sample';work.mkdir(parents=True,exist_ok=True)
jar=root/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar'
assert hashlib.file_digest(jar.open('rb'),'sha256').hexdigest()==json.loads((root/'docs/upstream-lock.json').read_text())['local_jar_sha256']
spec=json.loads((root/'tests/sam-sample-cases.json').read_text())
b=subprocess.run([str(root/'scripts/cargo-local'),'build','--locked','--message-format=json'],cwd=root,capture_output=True,text=True,check=True)
binary=next(json.loads(l)['executable'] for l in b.stdout.splitlines() if json.loads(l).get('executable'))
def run(c):
 name=c['case'];inp=work/(name+'.sam');inp.write_text(c['sam']);rows=[]
 for engine,cmd in [('gatk',['java','-XX:-UsePerfData','-jar',str(jar)]),('rust',[binary])]:
  out=work/(name+'.'+engine+'.out');out.unlink(missing_ok=True)
  args=c.get('args',['-I',str(inp),'-O',str(out)])
  args=[s.replace('{input}',str(inp)).replace('{output}',str(out)) for s in args]+c.get('extra',[])
  p=subprocess.run(cmd+['GetSampleName']+args,cwd=root,capture_output=True,timeout=60)
  (work/(name+'.'+engine+'.stderr')).write_bytes(p.stderr)
  rows.append({'engine':engine,'exit':p.returncode,'stdout':p.stdout.decode(),'output':out.read_text() if out.exists() else None,'has_diagnostic':bool(p.stderr)})
 good=all(r['exit']==c.get(r['engine']+'_exit',c['exit']) and r['stdout']=='' and r['output']==c.get(r['engine']+'_output',c['output']) for r in rows)
 protected=None
 if rows[1]['exit'] and '{output}' in c.get('args',['{output}']):
  out=work/(name+'.protected');out.write_bytes(b'old\n');args=c.get('args',['-I','{input}','-O','{output}']);args=[s.replace('{input}',str(inp)).replace('{output}',str(out)) for s in args]+c.get('extra',[])
  p=subprocess.run([binary,'GetSampleName']+args,cwd=root,capture_output=True,timeout=20);protected=p.returncode==c.get('rust_exit',c['exit']) and out.read_bytes()==b'old\n';good=good and protected
 exact=all(rows[0][k]==rows[1][k] for k in ['exit','stdout','output'])
 result={'case':name,'results':rows,'exact_match':exact,'classification':'exact' if exact else ('strict_header_rejection' if name.startswith('strict_') else 'failure_output_preservation_difference'),'output_preserved':protected,'pass':good};print(name,good,flush=True);return result
with concurrent.futures.ThreadPoolExecutor(max_workers=3) as pool:report=list(pool.map(run,spec))
(root/'docs/sam-sample-differential-results.json').write_text(json.dumps(report,indent=2)+'\n');assert all(r['pass'] for r in report),report
