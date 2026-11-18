#!/usr/bin/env python3
import pathlib,json,subprocess,hashlib,concurrent.futures
root=pathlib.Path(__file__).resolve().parents[1];work=root/'tests/work/padding';work.mkdir(exist_ok=True)
jar=root/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar'
assert hashlib.file_digest(jar.open('rb'),'sha256').hexdigest()==json.loads((root/'docs/upstream-lock.json').read_text())['local_jar_sha256']
source=root/'tests/work/interval/input.vcf.gz';gap=work/'gap.bed';gap.write_text('1\t10\t19\n');empty=work/'empty.bed';empty.write_text('')
b=subprocess.run([str(root/'scripts/cargo-local'),'build','--locked','--message-format=json'],cwd=root,capture_output=True,text=True,check=True)
binary=next(json.loads(l)['executable'] for l in b.stdout.splitlines() if json.loads(l).get('executable'))
def run(case):
 source=root/case.get('source','tests/work/interval/input.vcf.gz')
 name=case['case'];args=[{'BED_GAP':str(gap),'BED_EMPTY':str(empty)}.get(a,a) for a in case['args']];results=[]
 for engine,cmd in [('gatk',['java','-jar',str(jar)]),('rust',[binary])]:
  out=work/(name+'.'+engine+'.txt');out.unlink(missing_ok=True)
  r=subprocess.run(cmd+['CountVariants','-V',str(source),'-O',str(out)]+args,capture_output=True,timeout=60)
  (work/(name+'.'+engine+'.stderr')).write_bytes(r.stderr)
  results.append({'engine':engine,'exit':r.returncode,'stdout':r.stdout.decode(),'output_hex':out.read_bytes().hex() if out.exists() else None})
 def matches(r,code):return r['exit']==code and r['stdout']==(f"Tool returned:\n{case['count']}\n" if code==0 else '') and r['output_hex']==(str(case['count']).encode().hex() if code==0 else None)
 preserved=True
 if case['rust_exit']:
  out=work/(name+'.preserve');out.write_bytes(b'old\n');r=subprocess.run([binary,'CountVariants','-V',str(source),'-O',str(out)]+args,capture_output=True,timeout=30)
  preserved=r.returncode==case['rust_exit'] and not r.stdout and out.read_bytes()==b'old\n'
 exact=all(results[0][k]==results[1][k] for k in ['exit','stdout','output_hex'])
 row={'case':name,'results':results,'exact_match':exact,'classification':'exact' if exact else 'explicit_coordinate_overflow_rejection','output_preserved':preserved,'pass':matches(results[0],case['exit']) and matches(results[1],case['rust_exit']) and preserved}
 print(name,row['pass'],row['classification'],flush=True);return row
with concurrent.futures.ThreadPoolExecutor(max_workers=3) as p:report=list(p.map(run,json.loads((root/'tests/padding-cases.json').read_text())))
(root/'docs/padding-differential-results.json').write_text(json.dumps(report,indent=2)+'\n');assert all(r['pass'] for r in report),report
