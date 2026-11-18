#!/usr/bin/env python3
"""Native BGZF output, original command comparisons, HTSJDK and HTSlib index interoperability."""
import concurrent.futures,gzip,hashlib,json,pathlib,random,string,struct,subprocess,zlib
root=pathlib.Path(__file__).resolve().parents[1];w=root/'tests/work/bgzf-output';w.mkdir(parents=True,exist_ok=True)
jar=root/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar';assert hashlib.file_digest(jar.open('rb'),'sha256').hexdigest()==json.loads((root/'docs/upstream-lock.json').read_text())['local_jar_sha256'];java=['java','-XX:-UsePerfData','-jar',str(jar)]
b=subprocess.run([str(root/'scripts/cargo-local'),'build','--locked','--message-format=json'],capture_output=True,text=True,check=True);binary=next(json.loads(x)['executable'] for x in b.stdout.splitlines() if json.loads(x).get('executable'))
python=root/'upstream/csi-oracle-venv/bin/python';assert subprocess.check_output([str(python),'-c','import pysam;print(pysam.__version__,pysam.__samtools_version__)'],text=True).strip()=='0.23.3 1.21'
h='##fileformat=VCFv4.2\n##contig=<ID=chr1,length=1000000>\n##INFO=<ID=QD,Number=1,Type=Float,Description="QD">\n##FORMAT=<ID=GT,Number=1,Type=String,Description="GT">\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ta\tb\n'
rng=random.Random(5831);longid=''.join(rng.choices(string.ascii_letters+string.digits,k=100000))
def make(name,records,header=h):
 path=w/(name+'.vcf');path.write_text(header+''.join(records));return path
normal=[f'chr1\t{i+1}\trs{i}\tA\tG\t30\tPASS\tQD={1.5 if i%2 else 3.0}\tGT\t0/1\t1/1\n' for i in range(5000)]
inputs={'small':make('small',normal[:10]),'empty':make('empty',[]),'large':make('large',normal),'long':make('long',[normal[0].replace('rs0',longid)])}
asset=next(a for a in json.loads((root/'docs/select-samples-assets.json').read_text())['files'] if 'tetraploid' in a['path']);real=root/asset['path'];assert hashlib.sha256(real.read_bytes()).hexdigest()==asset['sha256'];inputs['real']=real
gh=h.replace('##INFO=<ID=QD', '##ALT=<ID=NON_REF,Description="Any alternate allele">\n##INFO=<ID=END,Number=1,Type=Integer,Description="end">\n##FORMAT=<ID=PL,Number=G,Type=Integer,Description="likelihoods">\n##INFO=<ID=QD')
inputs['gvcf']=make('gvcf',['chr1\t1\t.\tA\t<NON_REF>\t.\t.\tEND=100\tGT:PL\t0/0:0,30,300\t0/0:0,40,400\n','chr1\t101\t.\tA\tG,<NON_REF>\t30\t.\t.\tGT:PL\t0/1:40,0,60,80,100,120\t0/1:40,0,60,80,100,120\n'],gh)
# Each gather uses two ordered shards with identical headers, including empty tails.
shards={}
for name,path in inputs.items():
 lines=path.read_text().splitlines();header='\n'.join(x for x in lines if x.startswith('#'))+'\n';rows=[x+'\n' for x in lines if not x.startswith('#')];cut=len(rows)//2
 while cut and cut<len(rows) and rows[cut].split('\t')[:2]==rows[cut-1].split('\t')[:2]:cut+=1
 shards[name]=[make(name+'_part0',rows[:cut],header),make(name+'_part1',rows[cut:],header)]
flags=['-OVI','false','--add-output-vcf-command-line','false']
def arguments(tool,name,out):
 if tool=='GatherVcfs':return [tool,*sum((['-I',str(p)] for p in shards[name]),[]),'-O',str(out),'--CREATE_INDEX','false']
 return [tool,'-V',str(inputs[name]),'-O',str(out),*flags]+(['-filter','QUAL < 40.0','--filter-name','low'] if tool=='VariantFiltration' else [])
eof=bytes.fromhex('1f 8b 08 04 00 00 00 00 00 ff 06 00 42 43 02 00 1b 00 03 00 00 00 00 00 00 00 00 00')
def inspect(data):
 at=0;chunks=[];sizes=[]
 while at<len(data):
  assert data[at:at+16]==bytes.fromhex('1f8b08040000000000ff060042430200')
  size=struct.unpack_from('<H',data,at+16)[0]+1;assert 28<=size<=65536 and at+size<=len(data)
  raw=zlib.decompress(data[at+18:at+size-8],-15);crc,length=struct.unpack_from('<II',data,at+size-8);assert zlib.crc32(raw)==crc and len(raw)==length and length<=65536
  chunks.append(raw);sizes.append(size);at+=size
 assert data.endswith(eof) and chunks[-1]==b''
 return b''.join(chunks),sizes

def canonical(data):
 rows=[]
 for line in data.decode().splitlines():
  if line.startswith('##'):continue
  row=line.split('\t')
  if not line.startswith('#'):row[5]=None if row[5]=='.' else float(row[5]);row[7]=sorted(row[7].split(';'))
  rows.append(row)
 return rows

def run(job):
 tool,name=job;data=[];rows=[];out_rust=None
 for engine,cmd in [('gatk',java),('rust',[binary])]:
  out=w/(tool+'_'+name+'.'+engine+'.vcf.gz');out.unlink(missing_ok=True)
  for suffix in ['.idx','.tbi','.csi']:pathlib.Path(str(out)+suffix).unlink(missing_ok=True)
  p=subprocess.run(cmd+arguments(tool,name,out),capture_output=True,timeout=120);assert p.returncode==0,(tool,name,engine,p.stderr);decoded=gzip.decompress(out.read_bytes());data.append(decoded);rows.append(dict(engine=engine,exit=p.returncode,compressed_sha256=hashlib.sha256(out.read_bytes()).hexdigest(),decoded_sha256=hashlib.sha256(decoded).hexdigest()));assert not pathlib.Path(str(out)+'.tbi').exists()
  if engine=='rust':
   out_rust=out;raw,sizes=inspect(out.read_bytes());assert raw==decoded
   plain=w/(tool+'_'+name+'.plain.vcf');p=subprocess.run(cmd+arguments(tool,name,plain),capture_output=True);assert p.returncode==0 and plain.read_bytes()==decoded
 assert canonical(data[0])==canonical(data[1]),(tool,name,'record mismatch')
 # HTSlib independently reads bytes, creates TBI and CSI, and seeks every record.
 probe='''import pysam,sys,pathlib,json,hashlib
p=sys.argv[1]
with pysam.BGZFile(p,'rb') as f:raw=f.read()
before=hashlib.sha256(pathlib.Path(p).read_bytes()).hexdigest()
for csi in [False,True]:
 pysam.tabix_index(p,preset='vcf',force=True,csi=csi)
 with pysam.TabixFile(p,index=p+('.csi' if csi else '.tbi')) as f:
  rows=[row for contig in f.contigs for row in f.fetch(contig)]
  for contig in f.contigs:
   local=[r for r in rows if r.split('\\t')[0]==contig]
   for sample in [local[0],local[len(local)//2],local[-1]]:
    point=int(sample.split('\\t')[1]);expected=[]
    for r in local:
     cols=r.split('\\t');start=int(cols[1]);end=start+len(cols[3])-1
     for item in cols[7].split(';'):
      if item.startswith('END='):end=int(item[4:])
     if start<=point<=end:expected.append(r)
    assert list(f.fetch(contig,point-1,point))==expected
 assert rows==[l for l in raw.decode().splitlines() if not l.startswith('#')]
assert hashlib.sha256(pathlib.Path(p).read_bytes()).hexdigest()==before
print(len([l for l in raw.splitlines() if not l.startswith(b'#')]))
'''
 p=subprocess.run([str(python),'-c',probe,str(out_rust)],capture_output=True,text=True,timeout=60);assert p.returncode==0,p.stderr;count=int(p.stdout)
 # Original and Rust CountVariants can read the externally indexed native output.
 for engine,cmd in [('gatk',java),('rust',[binary])]:
  countout=w/(tool+'_'+name+'.'+engine+'.count');p=subprocess.run(cmd+['CountVariants','-V',str(out_rust),'-O',str(countout)],capture_output=True);assert p.returncode==0 and countout.read_text()==str(count),(tool,name,p.stderr)
 # Original IndexFeatureFile also indexes a fresh copy without recompression.
 copy=w/(tool+'_'+name+'.htsjdk.vcf.gz');copy.write_bytes(out_rust.read_bytes());pathlib.Path(str(copy)+'.tbi').unlink(missing_ok=True)
 p=subprocess.run(java+['IndexFeatureFile','-I',str(copy)],capture_output=True);assert p.returncode==0,p.stderr
 p=subprocess.run([binary,'CountVariants','-V',str(copy)],capture_output=True);assert p.returncode==0 and p.stdout.decode()==f'Tool returned:\n{count}\n'
 print(tool,name,'PASS',flush=True);return dict(tool=tool,input=name,results=rows,native_blocks=len(sizes),records=count,htslib_tbi_csi_seek=True,htsjdk_index_and_read=True,plain_decoded_exact=True,classification='semantic_records_original_metadata_differences_compressed_bytes_not_equal',**{'pass':True})
with concurrent.futures.ThreadPoolExecutor(max_workers=3) as pool:report=list(pool.map(run,[(t,n) for t in ['SelectVariants','VariantFiltration','GatherVcfs'] for n in inputs]))
(root/'docs/bgzf-output-results.json').write_text(json.dumps(report,indent=2)+'\n')
