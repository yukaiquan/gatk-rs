#!/usr/bin/env python3
"""Native TBI versus pinned IndexFeatureFile, checked by independent HTSlib and actual GATK interval seeks."""
import concurrent.futures,gzip,hashlib,json,pathlib,random,re,subprocess
from bam_fixtures import bgzf,block
root=pathlib.Path(__file__).resolve().parents[1];w=root/'tests/work/vcf-index';w.mkdir(parents=True,exist_ok=True)
jar=root/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar';assert hashlib.file_digest(jar.open('rb'),'sha256').hexdigest()==json.loads((root/'docs/upstream-lock.json').read_text())['local_jar_sha256'];java=['java','-XX:-UsePerfData','-jar',str(jar)]
b=subprocess.run([str(root/'scripts/cargo-local'),'build','--locked','--message-format=json'],capture_output=True,text=True,check=True);binary=next(json.loads(x)['executable'] for x in b.stdout.splitlines() if json.loads(x).get('executable'))
python=root/'upstream/csi-oracle-venv/bin/python';assert subprocess.check_output([str(python),'-c','import pysam;print(pysam.__version__,pysam.__samtools_version__)'],text=True).strip()=='0.23.3 1.21'
h='##fileformat=VCFv4.2\n##contig=<ID=chr2,length=536870912>\n##contig=<ID=chr1,length=536870912>\n##contig=<ID=unused,length=100>\n##ALT=<ID=NON_REF,Description="Any alternate">\n##INFO=<ID=END,Number=1,Type=Integer,Description="end">\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n'
def row(c,p,ref='A',alt='G',info='.',id='.'):
 return f'{c}\t{p}\t{id}\t{ref}\t{alt}\t30\tPASS\t{info}\n'
body=row('chr2',1)+row('chr2',1,alt='C')+row('chr2',16384,'AAA')+row('chr2',16385)+row('chr2',20000,alt='<NON_REF>',info='END=70000')+row('chr2',32768)+row('chr2',50000)+row('chr2',1000000)+row('chr1',5)
raw=(h+body).encode();inputs={f'block{n}':bgzf(raw,n) for n in [1,37,65536]}
inputs.update(empty=bgzf(h.encode(),29),crlf=bgzf(raw.replace(b'\n',b'\r\n'),31),no_newline=bgzf(raw.rstrip(b'\n'),41),no_eof=bgzf(raw)[:-28],boundary=bgzf((h+row('chr2',536870912)).encode()),long_span=bgzf((h+row('chr2',1,alt='<NON_REF>',info='END=536870912')+row('chr2',50000)).encode(),50),long_record=bgzf((h+row('chr2',1,id='r'*150000)+row('chr2',2)).encode(),65536),no_dictionary=bgzf(('\n'.join(l for l in h.splitlines() if not l.startswith('##contig='))+'\n'+body).encode()))
asset=next(a for a in json.loads((root/'docs/select-samples-assets.json').read_text())['files'] if 'tetraploid' in a['path']);real=(root/asset['path']).read_bytes();assert hashlib.sha256(real).hexdigest()==asset['sha256'];inputs['real']=bgzf(real,53)
# A record ends exactly at a full 65536-byte uncompressed block boundary.
pad=65536-len(h.encode())-len(row('chr2',1).encode())+1
inputs['exact_block_end']=bgzf((h+row('chr2',1,id='x'*pad)+row('chr2',20000)).encode(),65536)
plain=w/'native_source.vcf';plain.write_bytes(raw);native=w/'native_source.vcf.gz'
for suffix in ['.tbi','.csi','.idx']:pathlib.Path(str(native)+suffix).unlink(missing_ok=True)
p=subprocess.run([binary,'SelectVariants','-V',str(plain),'-O',str(native),'-OVI','false','--add-output-vcf-command-line','false'],capture_output=True);assert p.returncode==0,p.stderr
inputs['native_writer']=native.read_bytes()
# The independently generated query list probes record starts, ends, gaps and every bin boundary.
def queries(raw):
 records=[l.split('\t') for l in raw.decode().splitlines() if l and not l.startswith('#')];spans=[]
 for c in records:
  p=int(c[1]);end=p+len(c[3])-1
  for x in c[7].split(';'):
   if x.startswith('END='):end=int(x[4:])
  spans.append((c[0],p,end))
 q=set()
 for c,p,e in spans:
  for point in [max(1,p-1),p,min(536870912,p+1),e,min(536870912,e+1)]:q.add((c,point,point))
 for c in dict.fromkeys(x[0] for x in spans):
  for p in [1,16384,16385,32768,65536,131072,1048576,8388608,67108864,536870912]:q.add((c,p,p))
 return sorted(q)
probe='''import gzip,json,pysam,sys
path=sys.argv[1];queries=json.loads(sys.argv[2]);records=[l for l in gzip.decompress(open(path,'rb').read()).decode().splitlines() if l and not l.startswith('#')]
with pysam.TabixFile(path) as f:
 for contig,start,end in queries:
  expected=[]
  for row in records:
   c=row.split('\\t');pos=int(c[1]);stop=pos+len(c[3])-1
   for item in c[7].split(';'):
    if item.startswith('END='):stop=int(item[4:])
   if c[0]==contig and pos<=end and stop>=start:expected.append(row)
  got=list(f.fetch(contig,start-1,end)) if contig in f.contigs else []
  assert got==expected,(contig,start,end,len(got),len(expected))
print(len(queries))
'''
def run(item):
 name,compressed=item;decoded=gzip.decompress(compressed);q=queries(decoded);rows=[]
 for engine,cmd in [('gatk',java),('rust',[binary])]:
  source=w/(name+'.'+engine+'.vcf.gz');source.write_bytes(compressed);index=pathlib.Path(str(source)+'.tbi');index.write_bytes(b'previous index');before=source.read_bytes();p=subprocess.run(cmd+['IndexFeatureFile','-I',str(source)],capture_output=True,timeout=90);(w/(name+'.'+engine+'.stderr')).write_bytes(p.stderr);assert p.returncode==0,(name,engine,p.stderr)
  assert p.stdout.decode()==f'Tool returned:\n{index}\n',(name,engine,p.stdout);assert source.read_bytes()==before
  rawindex=gzip.decompress(index.read_bytes());assert rawindex[:4]==b'TBI\x01'
  p=subprocess.run([str(python),'-c',probe,str(source),json.dumps(q)],capture_output=True,text=True,timeout=90);assert p.returncode==0,(name,engine,p.stderr)
  p=subprocess.run([binary,'CountVariants','-V',str(source)],capture_output=True);count=sum(bool(l) and not l.startswith(b'#') for l in decoded.splitlines());assert p.returncode==0 and p.stdout.decode()==f'Tool returned:\n{count}\n'
  # Actual original interval queries exercise the generated chunks, not Rust's full scan.
  checked=0
  if name in ['block37','long_span','real','boundary','native_writer','exact_block_end']:
   lengths={m.group(1):int(m.group(2)) for m in re.finditer(r'##contig=<ID=([^,>]+),length=(\d+)',decoded.decode())}
   legal=[x for x in q if x[2]<=lengths.get(x[0],0)]
   for contig,start,end in legal[::max(1,len(legal)//4)][:5]:
    expected=sum(c[0]==contig and int(c[1])<=end and next((int(x[4:]) for x in c[7].split(';') if x.startswith('END=')),int(c[1])+len(c[3])-1)>=start for c in (l.split('\t') for l in decoded.decode().splitlines() if l and not l.startswith('#')))
    out=w/(name+'.'+engine+f'.{checked}.count');p=subprocess.run(java+['CountVariants','-V',str(source),'-L',f'{contig}:{start}-{end}','-O',str(out)],capture_output=True,timeout=90);assert p.returncode==0 and out.read_text()==str(expected),(name,engine,contig,start,p.stderr);checked+=1
  rows.append(dict(engine=engine,index_sha256=hashlib.sha256(index.read_bytes()).hexdigest(),htslib_queries=len(q),gatk_interval_queries=checked,records=count))
 print(name,'PASS',flush=True);return dict(case=name,results=rows,classification='query_equivalence_not_binary_index_identity',**{'pass':True})
with concurrent.futures.ThreadPoolExecutor(max_workers=3) as pool:report=list(pool.map(run,inputs.items()))
(root/'docs/vcf-index-results.json').write_text(json.dumps(report,indent=2)+'\n')
