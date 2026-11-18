#!/usr/bin/env python3
"""Run after interval_differential.py; check repeated -L union semantics."""
import pathlib,subprocess,json,hashlib,gzip,zlib,struct,concurrent.futures
root=pathlib.Path(__file__).resolve().parents[1];work=root/'tests/work/multi_interval';work.mkdir(exist_ok=True)
jar=root/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar'
assert hashlib.file_digest(jar.open('rb'),'sha256').hexdigest()==json.loads((root/'docs/upstream-lock.json').read_text())['local_jar_sha256']
seed=root/'tests/work/interval/input.vcf.gz';f=work/'input.vcf.gz';f.write_bytes(seed.read_bytes());pathlib.Path(str(f)+'.tbi').write_bytes(pathlib.Path(str(seed)+'.tbi').read_bytes())
raw=gzip.decompress(f.read_bytes());row=b'1\t10\t.\tA\tC\t.\tPASS\t.\n';assert raw.count(row)==1
raw=raw.replace(row,row+row)
def block(data):
 c=zlib.compressobj(wbits=-15);b=c.compress(data)+c.flush();return bytes.fromhex('1f8b08040000000000ff060042430200')+struct.pack('<H',len(b)+25)+b+struct.pack('<II',zlib.crc32(data),len(data))
dup=work/'duplicate.vcf.gz';dup.write_bytes(block(raw)+block(b''));pathlib.Path(str(dup)+'.tbi').unlink(missing_ok=True)
r=subprocess.run(['java','-jar',str(jar),'IndexFeatureFile','-I',str(dup)],capture_output=True,timeout=60);assert r.returncode==0,r.stderr
b=subprocess.run([str(root/'scripts/cargo-local'),'build','--locked','--message-format=json'],cwd=root,capture_output=True,text=True,check=True)
binary=next(json.loads(l)['executable'] for l in b.stdout.splitlines() if json.loads(l).get('executable'))
cases=[('deletion_bridge',['1:20-20','1:24-24'],0,1,f),('end_bridge',['1:30-31','1:39-40'],0,1,f),('overlap',['1:10-20','1:20-30'],0,3,f),('repeat',['1:10-10','1:10-10'],0,1,f),('two_contigs',['2:10-10','1:10-10'],0,2,f),('adjacent',['1:1-10','1:11-20'],0,2,f),('nested',['1:1-30','1:20-24'],0,3,f),('unsorted',['1:50-50','1:10-10','1:20-24'],0,3,f),('empty_union',['1:11-19','2:20-25'],0,0,f),('unknown_member',['1:10-10','3:1-10'],2,None,f),('invalid_member',['1:10-10','1:20-10'],2,None,f),('duplicate_records',['1:10-10','1:10-10'],0,2,dup)]
cases += [('whole_contigs',['1','2'],0,5,f),('whole_nested',['1','1:20-24'],0,4,f),('whole_invalid_member',['1','1:90-101'],2,None,f)]
def run(case):
 name,regions,code,count,source=case;results=[]
 args=[]
 for i,region in enumerate(regions):args += ['-L' if i%2==0 else '--intervals',region]
 for engine,cmd in [('gatk',['java','-jar',str(jar)]),('rust',[binary])]:
  output=work/(name+'.'+engine+'.txt');output.unlink(missing_ok=True)
  r=subprocess.run(cmd+['CountVariants','-V',str(source),'-O',str(output)]+args,capture_output=True,timeout=60)
  (work/(name+'.'+engine+'.stderr')).write_bytes(r.stderr)
  results.append({'engine':engine,'exit':r.returncode,'stdout':r.stdout.decode(),'output_hex':output.read_bytes().hex() if output.exists() else None})
 ok=all(r['exit']==code and r['stdout']==(f'Tool returned:\n{count}\n' if code==0 else '') and r['output_hex']==(str(count).encode().hex() if code==0 else None) for r in results)
 if code:
  output=work/(name+'.preserved.txt');output.write_bytes(b'old\n')
  r=subprocess.run([binary,'CountVariants','-V',str(source),'-O',str(output)]+args,capture_output=True,timeout=30)
  ok &= r.returncode==code and not r.stdout and output.read_bytes()==b'old\n'
 print(name,ok,flush=True);return {'case':name,'regions':regions,'results':results,'pass':ok}
with concurrent.futures.ThreadPoolExecutor(max_workers=3) as pool:report=list(pool.map(run,cases))
(root/'docs/multi-interval-differential-results.json').write_text(json.dumps(report,indent=2)+'\n');assert all(r['pass'] for r in report)
# Deliberately stale but structurally valid index. The correct count comes from
# the full data scan, and stderr must explicitly disclose that mode.
stale=work/'stale.vcf.gz';stale.write_bytes(dup.read_bytes());pathlib.Path(str(stale)+'.tbi').write_bytes(pathlib.Path(str(f)+'.tbi').read_bytes())
r=subprocess.run([binary,'CountVariants','-V',str(stale),'-L','1:10-10','-L','1:20-24'],capture_output=True,timeout=30)
safety={'case':'stale_index_full_scan','expected_count':3,'exit':r.returncode,'stdout':r.stdout.decode(),'mode_disclosed':b'index offsets are not used or checked against data' in r.stderr}
safety['pass']=r.returncode==0 and r.stdout==b'Tool returned:\n3\n' and safety['mode_disclosed']
(root/'docs/multi-interval-safety-results.json').write_text(json.dumps([safety],indent=2)+'\n');assert safety['pass'],safety
