#!/usr/bin/env python3
"""Synthetic BED intervals against pinned GATK; run after interval_differential.py."""
import pathlib,json,subprocess,hashlib,concurrent.futures
root=pathlib.Path(__file__).resolve().parents[1];work=root/'tests/work/bed';work.mkdir(exist_ok=True)
jar=root/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar'
assert hashlib.file_digest(jar.open('rb'),'sha256').hexdigest()==json.loads((root/'docs/upstream-lock.json').read_text())['local_jar_sha256']
source=root/'tests/work/interval/input.vcf.gz'
b=subprocess.run([str(root/'scripts/cargo-local'),'build','--locked','--message-format=json'],cwd=root,capture_output=True,text=True,check=True)
binary=next(json.loads(l)['executable'] for l in b.stdout.splitlines() if json.loads(l).get('executable'))
def run(case):
 source=root/case.get('source','tests/work/interval/input.vcf.gz')
 name=case['case'];bed=work/(name+'.bed');bed.write_bytes(case['data'].encode());args=['-L',str(bed)]+case.get('args',[])
 if 'second' in case:
  other=work/(name+'.second.bed');other.write_bytes(case['second'].encode());args+=['-L',str(other)]
 results=[];disclosed=True
 for engine,cmd in [('gatk',['java','-jar',str(jar)]),('rust',[binary])]:
  out=work/(name+'.'+engine+'.txt');out.unlink(missing_ok=True)
  r=subprocess.run(cmd+['CountVariants','-V',str(source),'-O',str(out)]+args,capture_output=True,timeout=60)
  (work/(name+'.'+engine+'.stderr')).write_bytes(r.stderr)
  if engine=='rust' and not case['data']:disclosed=b'empty BED adds no intervals' in r.stderr
  results.append({'engine':engine,'exit':r.returncode,'stdout':r.stdout.decode(),'output_hex':out.read_bytes().hex() if out.exists() else None})
 code=case['exit'];count=case['expected_count']
 ok=all(r['exit']==code and r['stdout']==(f'Tool returned:\n{count}\n' if code==0 else '') and r['output_hex']==(str(count).encode().hex() if code==0 else None) for r in results)
 preserved=True
 if code:
  out=work/(name+'.existing');out.write_bytes(b'previous\n');r=subprocess.run([binary,'CountVariants','-V',str(source),'-O',str(out)]+args,capture_output=True,timeout=30)
  preserved=r.returncode==code and not r.stdout and out.read_bytes()==b'previous\n'
 result={'case':name,'results':results,'empty_behavior_disclosed':disclosed,'failure_output_preserved':preserved,'pass':ok and disclosed and preserved};print(name,result['pass'],flush=True);return result
with concurrent.futures.ThreadPoolExecutor(max_workers=3) as pool:report=list(pool.map(run,json.loads((root/'tests/bed-cases.json').read_text())))
(root/'docs/bed-differential-results.json').write_text(json.dumps(report,indent=2)+'\n');assert all(r['pass'] for r in report),report
