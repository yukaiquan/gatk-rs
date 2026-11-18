#!/usr/bin/env python3
"""Official small CountVariants fixtures; data remains in ignored upstream/.
Use --fetch to restore exact hashed upstream resources. No large dbSNP download.
"""
import pathlib,json,hashlib,subprocess,sys,urllib.request,zlib,struct
root=pathlib.Path(__file__).resolve().parents[1];work=root/'tests/work/upstream_count';work.mkdir(exist_ok=True)
jar=root/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar'
assert hashlib.file_digest(jar.open('rb'),'sha256').hexdigest()==json.loads((root/'docs/upstream-lock.json').read_text())['local_jar_sha256']
for a in json.loads((root/'docs/upstream-countvariants-assets.json').read_text()):
 f=root/'upstream'/a['path']
 if not f.exists() and '--fetch' in sys.argv:
  f.parent.mkdir(parents=True,exist_ok=True);f.write_bytes(urllib.request.urlopen(a['url'],timeout=60).read())
 assert hashlib.sha256(f.read_bytes()).hexdigest()==a['sha256']
base=root/'upstream/src/test/resources/org/broadinstitute/hellbender/tools'
def block(data):
 c=zlib.compressobj(wbits=-15);b=c.compress(data)+c.flush();return bytes.fromhex('1f8b08040000000000ff060042430200')+struct.pack('<H',len(b)+25)+b+struct.pack('<II',zlib.crc32(data),len(data))
converted=work/'dictionary.vcf.gz';converted.write_bytes(block((base/'count_variants_withSequenceDict.vcf').read_bytes())+block(b''));pathlib.Path(str(converted)+'.tbi').unlink(missing_ok=True)
r=subprocess.run(['java','-jar',str(jar),'IndexFeatureFile','-I',str(converted)],capture_output=True,timeout=60);assert r.returncode==0,r.stderr
b=subprocess.run([str(root/'scripts/cargo-local'),'build','--locked','--message-format=json'],cwd=root,capture_output=True,text=True,check=True)
binary=next(json.loads(l)['executable'] for l in b.stdout.splitlines() if json.loads(l).get('executable'))
cases=[('original_vcf',base/'count_variants.vcf',[],26,0),('original_bgzf',base/'count_variants.blockgz.gz',[],26,0),('original_dictionary',base/'count_variants_withSequenceDict.vcf',[],26,0),('original_plain_interval',base/'count_variants_withSequenceDict.vcf',['-L','1'],14,0),('converted_dictionary_bgzf_interval',converted,['-L','1'],14,0)]
report=[]
for name,source,args,count,rust_code in cases:
 results=[]
 for engine,cmd in [('gatk',['java','-jar',str(jar)]),('rust',[binary])]:
  out=work/(name+'.'+engine+'.txt');out.unlink(missing_ok=True)
  r=subprocess.run(cmd+['CountVariants','-V',str(source),'-O',str(out)]+args,capture_output=True,timeout=60)
  (work/(name+'.'+engine+'.stderr')).write_bytes(r.stderr)
  results.append({'engine':engine,'exit':r.returncode,'stdout':r.stdout.decode(),'output_hex':out.read_bytes().hex() if out.exists() else None})
 def matches(r,code):return r['exit']==code and r['stdout']==(f'Tool returned:\n{count}\n' if code==0 else '') and r['output_hex']==(str(count).encode().hex() if code==0 else None)
 exact=all(results[0][k]==results[1][k] for k in ['exit','stdout','output_hex'])
 report.append({'case':name,'expected_count':count,'results':results,'exact_match':exact,'classification':'exact' if exact else 'explicit_unsupported_plain_interval','pass':matches(results[0],0) and matches(results[1],rust_code)})
 print(name,report[-1]['pass'],report[-1]['classification'],flush=True)
(root/'docs/upstream-countvariants-results.json').write_text(json.dumps(report,indent=2)+'\n');assert all(r['pass'] for r in report)
