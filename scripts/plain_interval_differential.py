#!/usr/bin/env python3
"""Original-generated linear IDX, ordinary VCF intervals and stale/corrupt indices."""
import pathlib,json,subprocess,gzip,hashlib,struct,concurrent.futures,sys
root=pathlib.Path(__file__).resolve().parents[1];work=root/'tests/work/plain_interval';work.mkdir(exist_ok=True)
jar=root/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar'
assert hashlib.file_digest(jar.open('rb'),'sha256').hexdigest()==json.loads((root/'docs/upstream-lock.json').read_text())['local_jar_sha256']
data=gzip.decompress((root/'tests/work/interval/input.vcf.gz').read_bytes())
seed=work/'seed.vcf';seed.write_bytes(data);ip=pathlib.Path(str(seed)+'.idx');ip.unlink(missing_ok=True)
r=subprocess.run(['java','-jar',str(jar),'IndexFeatureFile','-I',str(seed)],capture_output=True,timeout=60);assert r.returncode==0,r.stderr
dynamic_index=ip.read_bytes()
# Construct a minimal single-bin-per-contig linear fixture from the known sorted
# synthetic data. The official GATK reader below independently validates it.
lines=data.splitlines(keepends=True);offset=0;groups={}
for line in lines:
 if not line.startswith(b'#'):
  fields=line.rstrip().split(b'\t');groups.setdefault(fields[0],[]).append((offset,len(line)))
 offset+=len(line)
index=b'TIDX'+struct.pack('<II',1,3)+str(seed).encode()+b'\0'+struct.pack('<QQ',len(data),0)+b'\0'+struct.pack('<II',0,0)+struct.pack('<I',len(groups))
for name,records in groups.items():
 start=records[0][0];end=records[-1][0]+records[-1][1]
 index+=name+b'\0'+struct.pack('<IIIIIQQ',100000,1,100,0,len(records),start,end)
ip.write_bytes(index)
# Locate the first chromosome feature-count field in this officially generated index.
pos=index.index(b'\0',12)+1+16;pos=index.index(b'\0',pos)+1+4
props=struct.unpack_from('<I',index,pos)[0];pos+=4
for _ in range(props):
 pos=index.index(b'\0',pos)+1;pos=index.index(b'\0',pos)+1
pos+=4;pos=index.index(b'\0',pos)+1
bad_count=bytearray(index);old=struct.unpack_from('<I',index,pos+16)[0];struct.pack_into('<I',bad_count,pos+16,old+1)
scenarios=[('whole',data,index,['1'],0,4),('union',data,index,['1:10-10','2:10-10'],0,2),('gap',data,index,['1:11-19'],0,0),('missing',data,None,['1'],2,None),('junk',data,b'junk',['1'],3,None),('truncated',data,index[:25],['1'],3,None),('size_mismatch',data+b'\n',index,['1'],3,None),('count_mismatch',data,bytes(bad_count),['1'],2,None)]
scenarios.append(('dynamic_type',data,dynamic_index,['1'],0,4))
probe='--probe' in sys.argv
if not probe:
 b=subprocess.run([str(root/'scripts/cargo-local'),'build','--locked','--message-format=json'],cwd=root,capture_output=True,text=True,check=True)
 binary=next(json.loads(l)['executable'] for l in b.stdout.splitlines() if json.loads(l).get('executable'))
def run(case):
 name,vcf,idx,regions,rust_code,count=case;f=work/(name+'.vcf');f.write_bytes(vcf);ip=pathlib.Path(str(f)+'.idx');ip.unlink(missing_ok=True)
 if idx is not None:ip.write_bytes(idx)
 args=[]
 for region in regions:args+=['-L',region]
 results=[]
 for engine,cmd in [('gatk',['java','-jar',str(jar)])]+([] if probe else [('rust',[binary])]):
  out=work/(name+'.'+engine+'.txt');out.unlink(missing_ok=True)
  r=subprocess.run(cmd+['CountVariants','-V',str(f),'-O',str(out)]+args,capture_output=True,timeout=60)
  (work/(name+'.'+engine+'.stderr')).write_bytes(r.stderr)
  results.append({'engine':engine,'exit':r.returncode,'stdout':r.stdout.decode(),'output_hex':out.read_bytes().hex() if out.exists() else None})
 record={'case':name,'results':results}
 if not probe:
  oracle_code=2 if name=='missing' else (3 if name in ['junk','truncated'] else 0)
  oracle_count={'whole':4,'union':2,'gap':0,'size_mismatch':4,'count_mismatch':4,'dynamic_type':4}.get(name)
  oracle={'exit':oracle_code,'stdout':f'Tool returned:\n{oracle_count}\n' if oracle_code==0 else '', 'output_hex':str(oracle_count).encode().hex() if oracle_code==0 else None}
  record['exact_match']=all(results[0][k]==results[1][k] for k in ['exit','stdout','output_hex'])
  record['classification']='exact' if record['exact_match'] else ('unsupported_index_type' if name=='dynamic_type' else 'stricter_consistency_check')
  record['pass']=all(results[0][k]==oracle[k] for k in ['exit','stdout','output_hex']) and results[1]['exit']==rust_code and results[1]['stdout']==(f'Tool returned:\n{count}\n' if rust_code==0 else '') and results[1]['output_hex']==(str(count).encode().hex() if rust_code==0 else None)
  if rust_code:
   out=work/(name+'.preserve');out.write_bytes(b'previous\n');r=subprocess.run([binary,'CountVariants','-V',str(f),'-O',str(out)]+args,capture_output=True,timeout=30)
   record['output_preserved']=r.returncode==rust_code and not r.stdout and out.read_bytes()==b'previous\n';record['pass'] &= record['output_preserved']
 print(name,results,flush=True);return record
with concurrent.futures.ThreadPoolExecutor(max_workers=3) as pool:report=list(pool.map(run,scenarios))
(work/'probe.json' if probe else root/'docs/plain-interval-differential-results.json').write_text(json.dumps(report,indent=2)+'\n')
if not probe:assert all(r['pass'] for r in report)

if not probe:
 # Same-size/same-count content changes are not identity-detectable by these
 # metadata checks. Verify the count is derived from changed data, not offsets.
 changed=data.replace(b'1\t10\t.',b'1\t11\t.',1);assert changed!=data and len(changed)==len(data)
 f=work/'same_size_change.vcf';f.write_bytes(changed);pathlib.Path(str(f)+'.idx').write_bytes(index)
 r=subprocess.run([binary,'CountVariants','-V',str(f),'-L','1:10-10'],capture_output=True,timeout=30)
 check={'case':'same_size_same_counts_change','content_hash_changed':hashlib.sha256(changed).hexdigest()!=hashlib.sha256(data).hexdigest(),'exit':r.returncode,'stdout':r.stdout.decode(),'mode_disclosed':b'full-file scan' in r.stderr}
 check['pass']=check['content_hash_changed'] and r.returncode==0 and r.stdout==b'Tool returned:\n0\n' and check['mode_disclosed']
 (root/'docs/plain-scan-semantics-results.json').write_text(json.dumps([check],indent=2)+'\n');assert check['pass']
