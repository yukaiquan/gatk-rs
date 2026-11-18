#!/usr/bin/env python3
"""Ordered shard gathering against pinned Picard bundled in GATK 4.7.0.0."""
import concurrent.futures,gzip,hashlib,json,pathlib,subprocess
from bam_fixtures import bgzf
root=pathlib.Path(__file__).resolve().parents[1];w=root/'tests/work/gather';w.mkdir(parents=True,exist_ok=True)
jar=root/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar';assert hashlib.file_digest(jar.open('rb'),'sha256').hexdigest()==json.loads((root/'docs/upstream-lock.json').read_text())['local_jar_sha256'];java=['java','-XX:-UsePerfData','-jar',str(jar)]
b=subprocess.run([str(root/'scripts/cargo-local'),'build','--locked','--message-format=json'],capture_output=True,text=True,check=True);binary=next(json.loads(x)['executable'] for x in b.stdout.splitlines() if json.loads(x).get('executable'))
h='##fileformat=VCFv4.2\n##contig=<ID=2,length=1000>\n##contig=<ID=1,length=1000>\n##INFO=<ID=END,Number=1,Type=Integer,Description="end">\n##FORMAT=<ID=GT,Number=1,Type=String,Description="GT">\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ta\tb\n'
def body(points):return ''.join(f'{c}\t{p}\t.\tA\tG\t30\tPASS\t.\tGT\t0/1\t1/1\n' for c,p in points)
def make(name,points,header=h):
 p=w/(name+'.vcf');p.write_text(header+body(points));return p
parts={'a':make('a',[('2',1),('2',2)]),'b':make('b',[('2',3),('2',4)]),'c':make('c',[('1',1),('1',2)]),'empty':make('empty',[]),'same':make('same',[('2',2),('2',4)]),'unsorted':make('unsorted',[('2',5),('2',3)]),'dupwithin':make('dupwithin',[('2',1),('2',1)]),'wrongcontig':make('wrongcontig',[('3',1)]),'wronglength':make('wronglength',[('2',3)],h.replace('length=1000','length=999')),'samples':make('samples',[('2',3)],h.replace('\ta\tb\n','\ta\tc\n')),'meta':make('meta',[('2',3)],h.replace('Description="end"','Description="other"')),'provenance':make('provenance',[('2',3)],h.replace('#CHROM','##GATKCommandLine=<ID=caller,CommandLine="different shard">\n#CHROM')),'beyond':make('beyond',[('2',1001)]),'latebad':make('latebad',[('2',3)])}
parts['latebad'].write_text(parts['latebad'].read_text()+body([('2',4)]).replace('\tA\tG','\tA\tA'))
# Deletion/reference-block span overlap is not a coordinate-order collision.
parts['span']=make('span',[('2',1)]);parts['span'].write_text(parts['span'].read_text().replace('\tPASS\t.','\tPASS\tEND=100'))
for name in ['a','b','c','empty']:
 p=w/(name+'.vcf.gz');p.write_bytes(bgzf(parts[name].read_bytes(),37));parts[name+'gz']=p
ordinary=w/'ordinary.vcf.gz';ordinary.write_bytes(gzip.compress(parts['a'].read_bytes()));parts['ordinary']=ordinary
# Optional indices: missing is allowed; malformed existing TBI must fail.
pathlib.Path(str(parts['agz'])+'.tbi').unlink(missing_ok=True)
for name in ['badindex','indexed']:
 p=w/(name+'.vcf.gz');p.write_bytes(parts['agz'].read_bytes());parts[name]=p
pathlib.Path(str(parts['badindex'])+'.tbi').write_bytes(b'not an index')
p=subprocess.run(java+['IndexFeatureFile','-I',str(parts['indexed'])],capture_output=True);assert p.returncode==0,p.stderr
profiles=[('normal',['a','b','c'],0,None),('badindex',['badindex','b'],3,None),('indexed',['indexed','b'],0,None),('single',['a'],0,None),('empty',['empty','a','empty','b','empty'],0,None),('all_empty',['empty','empty'],0,None),('bgzf',['agz','bgz','cgz'],0,None),('mixed',['a','bgz','c'],0,None),('span',['span','b'],0,None),('within_duplicate',['dupwithin','b'],0,None),('same',['a','same'],4,None),('reverse',['b','a'],4,None),('repeat',['a','a'],4,None),('unsorted',['a','unsorted'],0,2),('samples',['a','samples'],4,None),('dictionary',['a','wronglength'],1,None),('metadata',['a','meta'],0,2),('provenance',['a','provenance'],0,None),('unknowncontig',['a','wrongcontig'],4,2),('beyond',['a','beyond'],0,2),('latebad',['a','latebad'],4,3),('ordinary',['ordinary','b'],0,2)]
# Genuine multi-sample caller output split into consecutive shards.
a=next(x for x in json.loads((root/'docs/select-samples-assets.json').read_text())['files'] if 'tetraploid' in x['path']);raw=(root/a['path']).read_bytes();assert hashlib.sha256(raw).hexdigest()==a['sha256'];lines=raw.decode().splitlines();header='\n'.join(l for l in lines if l.startswith('#'))+'\n';records=[l for l in lines if not l.startswith('#')];cut=len(records)//2
while cut<len(records) and records[cut].split('\t')[:2]==records[cut-1].split('\t')[:2]:cut+=1
for i,rows in enumerate([records[:cut],records[cut:]]):
 p=w/f'real{i}.vcf';p.write_text(header+'\n'.join(rows)+'\n');parts[f'real{i}']=p
profiles.append(('real',['real0','real1'],0,None))
def normalized(raw):
 rows=[]
 for line in raw.decode().splitlines():
  if line.startswith('##'):continue
  c=line.split('\t')
  if not line.startswith('#'):c[5]=None if c[5]=='.' else float(c[5]);c[7]=sorted(c[7].split(';'))
  rows.append(c)
 return rows
def run(job):
 name,keys,expected,rust=job;rows=[];data=[]
 for engine,cmd in [('gatk',java),('rust',[binary])]:
  out=w/(name+'.'+engine+'.vcf');out.write_text('previous\n');args=sum((['-I',str(parts[k])] for k in keys),[]);p=subprocess.run(cmd+['GatherVcfs']+args+['-O',str(out),'--CREATE_INDEX','false'],capture_output=True,timeout=90);(w/(name+'.'+engine+'.stderr')).write_bytes(p.stderr);raw=out.read_bytes() if out.exists() else b'';rows.append(dict(engine=engine,exit=p.returncode,stdout=p.stdout.decode(),preserved=raw==b'previous\n',sha256=hashlib.sha256(raw).hexdigest()));data.append(normalized(raw) if p.returncode==0 else None)
 good=rows[0]['exit']==expected and rows[1]['exit']==(expected if rust is None else rust)
 if expected==0 and rust is None:good &= data[0]==data[1] and rows[0]['stdout']==rows[1]['stdout']=='Tool returned:\n0\n'
 else:good &= rows[1]['preserved']
 print(name,good,rows if not good else '',flush=True);return dict(case=name,results=rows,classification='semantic_records_metadata_difference' if expected==0 and rust is None else 'explicit_stricter_rejection' if rust is not None else 'matching_exit_protected_output',**{'pass':bool(good)})
with concurrent.futures.ThreadPoolExecutor(max_workers=3) as pool:report=list(pool.map(run,profiles))
# Gather -> hard-filter -> table pipeline on same-sample shards.
outputs=[]
for engine,cmd in [('gatk',java),('rust',[binary])]:
 gathered=w/('normal.'+engine+'.vcf');filtered=w/(engine+'.filtered.vcf');table=w/(engine+'.table.tsv')
 for args in [['VariantFiltration','-V',str(gathered),'-O',str(filtered),'-filter','QUAL < 40.0','--filter-name','low','-OVI','false','--add-output-vcf-command-line','false'],['VariantsToTable','-V',str(filtered),'-O',str(table),'-F','CHROM','-F','POS','-F','FILTER','-GF','GT','--show-filtered']]:
  p=subprocess.run(cmd+args,capture_output=True);assert p.returncode==0,p.stderr
 outputs.append(table.read_bytes())
report.append(dict(case='gather_filter_table',**{'pass':outputs[0]==outputs[1]}))
(root/'docs/gather-results.json').write_text(json.dumps(report,indent=2)+'\n');assert all(x['pass'] for x in report),[x for x in report if not x['pass']]
