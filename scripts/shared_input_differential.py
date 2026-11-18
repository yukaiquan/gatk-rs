import concurrent.futures,gzip,hashlib,json,pathlib,struct,subprocess,zlib
r=pathlib.Path.cwd();w=r/'tests/work/shared-input';w.mkdir(exist_ok=True);jar=r/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar'
assert hashlib.file_digest(jar.open('rb'),'sha256').hexdigest()==json.loads((r/'docs/upstream-lock.json').read_text())['local_jar_sha256']
def block(d):
 c=zlib.compressobj(wbits=-15);c=c.compress(d)+c.flush();return bytes.fromhex('1f8b08040000000000ff060042430200')+struct.pack('<H',len(c)+25)+c+struct.pack('<II',zlib.crc32(d),len(d))
h=b'##fileformat=VCFv4.2\n##contig=<ID=1,length=100>\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n';row=b'1\t1\t.\tA\tC,G\t.\tPASS\t.\n';row2=b'1\t2\t.\tG\tT\t.\tPASS\t.\n';data=h+row+row2;payload=block(h+row)+block(row2)+block(b'');seed=w/'seed.vcf.gz';seed.write_bytes(payload)
p=subprocess.run(['java','-XX:-UsePerfData','-jar',str(jar),'IndexFeatureFile','-I',str(seed)],capture_output=True,timeout=60);assert p.returncode==0,p.stderr;index=pathlib.Path(str(seed)+'.tbi').read_bytes()
first=bytearray(block(h+row));first[-8]^=1;later=bytearray(block(row2));later[-8]^=1;badindex=bytearray(index);badindex[-8]^=1
cases=[('plain',data,None),('bgzf',payload,index),('bgzf_missing',payload,None),('gzip_missing',gzip.compress(data,mtime=0),None),('gzip_indexed',gzip.compress(data,mtime=0),index),('bad_first_crc',bytes(first)+block(row2)+block(b''),index),('bad_later_crc',block(h+row)+bytes(later)+block(b''),index),('truncated',payload[:-5],index),('empty_index',payload,gzip.compress(b'',mtime=0)),('bad_index_crc',payload,bytes(badindex)),('malformed_index',payload,gzip.compress(b'bad',mtime=0)),('split_molten',payload,index)]
rich = next(c for c in json.loads((r/'tests/molten-cases.json').read_text()) if c['case']=='split')
rich_data=rich['vcf'].encode();rich_payload=block(rich_data[:100])+block(rich_data[100:])+block(b'')
rich_source=w/'rich-seed.vcf.gz';rich_source.write_bytes(rich_payload)
p=subprocess.run(['java','-XX:-UsePerfData','-jar',str(jar),'IndexFeatureFile','-I',str(rich_source)],capture_output=True,timeout=60);assert p.returncode==0,p.stderr
cases.append(('rich',rich_payload,pathlib.Path(str(rich_source)+'.tbi').read_bytes()))
b=subprocess.run([str(r/'scripts/cargo-local'),'build','--locked','--message-format=json'],cwd=r,capture_output=True,text=True,check=True)
binary=next(json.loads(l)['executable'] for l in b.stdout.splitlines() if json.loads(l).get('executable'))
expectations=json.loads((r/'tests/shared-input-cases.json').read_text())
def run(c):
 name,d,idx=c;v=w/(name+('.vcf' if name=='plain' else '.vcf.gz'));v.write_bytes(d);ip=pathlib.Path(str(v)+'.tbi');ip.unlink(missing_ok=True)
 if idx is not None:ip.write_bytes(idx)
 records=[]
 for command in ['CountVariants','VariantsToTable']:
  args=[] if command=='CountVariants' else (rich['args'] if name=='rich' else expectations[name]['args'])
  code=expectations[name]['exit'];rust_code=3 if name in ['bad_first_crc','bad_later_crc','bad_index_crc'] else code
  expected_output=('2' if code==0 else None) if command=='CountVariants' else (rich['output'] if name=='rich' else expectations[name]['output'])
  results=[]
  for engine,cmd in [('gatk',['java','-XX:-UsePerfData','-jar',str(jar)]),('rust',[binary])]:
   out=w/(name+'.'+command+'.'+engine+'.txt');out.unlink(missing_ok=True)
   p=subprocess.run(cmd+[command,'-V',str(v),'-O',str(out)]+args,capture_output=True,timeout=60);(w/(name+'.'+command+'.'+engine+'.stderr')).write_bytes(p.stderr)
   diagnostic=next((l for l in p.stderr.decode(errors='replace').splitlines() if l.startswith('ERROR:') or 'Exception' in l or 'A USER ERROR' in l),None) if p.returncode else None
   results.append({'engine':engine,'exit':p.returncode,'stdout':p.stdout.decode(),'output':out.read_bytes().decode() if out.exists() else None,'error':diagnostic})
  def correct(x,status):return x['exit']==status and x['stdout']==('Tool returned:\n2\n' if command=='CountVariants' and status==0 else '') and x['output']==(expected_output if status==0 else None) and (not status or bool(x['error']))
  good=correct(results[0],code) and correct(results[1],rust_code)
  protected=None
  if rust_code:
   out=w/(name+'.'+command+'.protected');out.write_bytes(b'old\n')
   p=subprocess.run([binary,command,'-V',str(v),'-O',str(out)]+args,capture_output=True,timeout=30)
   protected=p.returncode==rust_code and not p.stdout and out.read_bytes()==b'old\n';good=good and protected
  exact=all(results[0][k]==results[1][k] for k in ['exit','stdout','output'])
  item={'case':name,'command':command,'results':results,'output_preserved':protected,'classification':'exact' if exact else 'stricter_crc_rejection','pass':bool(good)}
  print(name,command,item['pass'],item['classification'],flush=True);records.append(item)
 return records
with concurrent.futures.ThreadPoolExecutor(max_workers=3) as p:report=[row for group in p.map(run,cases) for row in group]
(r/'docs/shared-input-differential-results.json').write_text(json.dumps(report,indent=2)+'\n');assert all(x['pass'] for x in report),report
