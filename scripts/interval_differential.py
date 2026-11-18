#!/usr/bin/env python3
import pathlib,subprocess,json,hashlib,zlib,struct,concurrent.futures,sys
root=pathlib.Path(__file__).resolve().parents[1];work=root/'tests/work/interval';work.mkdir(exist_ok=True)
jar=root/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar'
assert hashlib.file_digest(jar.open('rb'),'sha256').hexdigest()==json.loads((root/'docs/upstream-lock.json').read_text())['local_jar_sha256']
vcf=b'##fileformat=VCFv4.2\n##contig=<ID=1,length=100>\n##contig=<ID=2,length=100>\n##INFO=<ID=END,Number=1,Type=Integer,Description="End">\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n1\t10\t.\tA\tC\t.\tPASS\t.\n1\t20\t.\tATTTT\tA\t.\tPASS\t.\n1\t30\t.\tA\t<NON_REF>\t.\tPASS\tEND=40\n1\t50\t.\tA\tC,G\t.\tPASS\t.\n2\t10\t.\tA\tC\t.\tPASS\t.\n'
def block(data):
 c=zlib.compressobj(wbits=-15);b=c.compress(data)+c.flush();return bytes.fromhex('1f8b08040000000000ff060042430200')+struct.pack('<H',len(b)+25)+b+struct.pack('<II',zlib.crc32(data),len(data))
f=work/'input.vcf.gz';f.write_bytes(block(vcf)+block(b''));pathlib.Path(str(f)+'.tbi').unlink(missing_ok=True)
r=subprocess.run(['java','-jar',str(jar),'IndexFeatureFile','-I',str(f)],capture_output=True,timeout=60);assert r.returncode==0,r.stderr
cases=[('point','1:10-10',0,1),('boundary_miss','1:11-19',0,0),('deletion_overlap','1:24-24',0,1),('deletion_after','1:25-25',0,0),('end_overlap','1:40-40',0,1),('end_after','1:41-49',0,0),('all','1:1-100',0,4),('second_contig','2:10-10',0,1),('unknown','3:1-10',2,None),('reversed','1:20-10',2,None),('out_of_bounds','1:90-101',2,None),('zero','1:0-10',2,None)]
probe='--probe' in sys.argv
if not probe:
 b=subprocess.run([str(root/'scripts/cargo-local'),'build','--locked','--message-format=json'],cwd=root,capture_output=True,text=True,check=True)
 binary=next(json.loads(l)['executable'] for l in b.stdout.splitlines() if json.loads(l).get('executable'))
def run(case):
 name,interval,code,count=case;results=[]
 for engine,cmd in [('gatk',['java','-jar',str(jar)])]+([] if probe else [('rust',[binary])]):
  out=work/(name+'.'+engine+'.txt');out.unlink(missing_ok=True)
  r=subprocess.run(cmd+['CountVariants','-V',str(f),'-L',interval,'-O',str(out)],capture_output=True,timeout=60)
  (work/(name+'.'+engine+'.stderr')).write_bytes(r.stderr)
  results.append({'engine':engine,'exit':r.returncode,'stdout':r.stdout.decode(),'output_hex':out.read_bytes().hex() if out.exists() else None})
 result={'case':name,'interval':interval,'results':results}
 if not probe:
  result['pass']=all(x['exit']==code and x['stdout']==(f'Tool returned:\n{count}\n' if code==0 else '') and x['output_hex']==(str(count).encode().hex() if code==0 else None) for x in results)
 print(name,results,flush=True);return result
with concurrent.futures.ThreadPoolExecutor(max_workers=3) as pool:report=list(pool.map(run,cases))
(work/'probe.json' if probe else root/'docs/interval-differential-results.json').write_text(json.dumps(report,indent=2)+'\n')
if not probe:assert all(r['pass'] for r in report)
