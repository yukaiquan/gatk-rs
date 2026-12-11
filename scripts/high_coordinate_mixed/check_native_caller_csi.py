"""Native Caller bundle generation; HTSlib is read-only, queries use END overlap."""
import argparse,concurrent.futures,gzip,hashlib,json,os,subprocess
from pathlib import Path
import pysam
p=argparse.ArgumentParser()
for n in ('fixture','caller','empty','oracle','bin-dir','indexer','output'):p.add_argument('--'+n,type=Path,required=True)
a=p.parse_args();f=a.fixture.resolve();c=a.caller.resolve();e=a.empty.resolve();o=a.oracle.resolve();b=a.bin_dir.resolve();out=a.output.resolve();out.mkdir(exist_ok=False)
for root,manifest in [(f,'input-sha256.json'),(f,'sha256.json'),(o,'sha256.json')]:
 for name,digest in json.loads((root/manifest).read_text()).items():
  with (root/name).open('rb') as h:assert hashlib.file_digest(h,'sha256').hexdigest()==digest
spec={'TWO':('check_absolute_hexaploid_two_dev',f/'TWO.bam',c/'TWO.g.vcf',f/'TWO-full.g.vcf'),'REF':('check_absolute_six_reference_dev',f/'REF.bam',c/'REF.g.vcf',f/'REF-full.g.vcf'),'EMPTY6':('check_absolute_empty_six_dev',o/'EMPTY6.bam',e/'empty.g.vcf',o/'EMPTY6.g.vcf')}
commands=[]
def cmd(name,target,bundle=True,indexer=None,bam=None):
 exe,raw,_,_=spec[name]
 return [str(b/exe)]+(['--output-csi-bundle',str(indexer or a.indexer.resolve())] if bundle else [])+[str(f/'ref.fa'),str(bam or raw),'artificialHigh:536871312-536872312',str(target)]
def run(command,label):
 commands.append(command);r=subprocess.run(command,capture_output=True,text=True,env=os.environ|{'PATH':''});(out/(label+'.log')).write_text(r.stdout+r.stderr);return r
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
EOF=bytes.fromhex('1f8b08040000000000ff0600424302001b0003000000000000000000')
rows=lambda text:[l for l in text.splitlines() if not l.startswith('#')]
def positive(name):
 target=out/name;r=run(cmd(name,target),name);assert r.returncode==0,r.stderr;assert 'full reference audits: 1' in r.stderr
 assert sorted(x.name for x in target.iterdir())==['sample.g.vcf.gz','sample.g.vcf.gz.csi']
 v=target/'sample.g.vcf.gz';raw=v.read_bytes();assert raw.endswith(EOF);decoded=gzip.decompress(raw)
 assert decoded==spec[name][2].read_bytes();assert rows(decoded.decode())==rows(spec[name][3].read_text())
 with pysam.VariantFile(str(v)) as h:records=list(h);assert list(h.header.samples)==[name]
 # 1-based closed query endpoints. Include each block's END and both neighbors,
 # interior points, intervals crossing boundaries, and outside/whole-window ranges.
 ranges={(536871311,536871311),(536872313,536872313),(536871312,536872312),(536871700,536871900)}
 for r in records:
  start,end=r.pos,r.stop
  for x in (start-1,start,(start+end)//2,end,end+1):ranges.add((x,x))
  ranges.add((max(1,end-1),end+1))
 queries=[]
 with pysam.VariantFile(str(v)) as h:
  for lo,hi in sorted(ranges):
   got=[str(r) for r in h.fetch('artificialHigh',lo-1,hi)]
   want=[str(r) for r in records if r.pos<=hi and r.stop>=lo]
   assert got==want,(name,lo,hi,got,want);queries.append([lo,hi,len(got)])
 if name=='EMPTY6':
  assert len(records)==1 and records[0].pos==536871312 and records[0].stop==536872312
  assert [536871700,536871900,1] in queries
 before={x.name:sha(x) for x in target.iterdir()};r=run(cmd(name,target),name+'-existing');assert r.returncode!=0 and before=={x.name:sha(x) for x in target.iterdir()}
 plain=out/(name+'.g.vcf');r=run(cmd(name,plain,False),name+'-plain');assert r.returncode==0 and plain.read_bytes()==decoded
 return {'sample':name,'records':len(records),'plain_bytes_equal':True,'Broad_data_lines_equal':True,'EOF':True,'END_overlap_queries':queries,'hashes':before}
with concurrent.futures.ThreadPoolExecutor(max_workers=3) as pool:results=list(pool.map(positive,spec))
def negative(case):
 label,name,indexer,bam=case;target=out/label;r=run(cmd(name,target,indexer=indexer,bam=bam),label);assert r.returncode!=0 and not target.exists();return label,r.stderr.strip()
with concurrent.futures.ThreadPoolExecutor(max_workers=2) as pool:
 negatives=dict(pool.map(negative,[('index-failure','EMPTY6',Path('/bin/false'),None),('wrong-empty-input','EMPTY6',None,f/'REF.bam')]))
assert 'native CSI index stage failed' in negatives['index-failure']
assert not list(out.glob('.gatk-dev-csi-*'))
report={'results':results,'negatives':negatives,'staging_residue':False,'generation':'Rust BGZF writer and native gatkrs IndexFeatureFile; empty PATH','HTSlib':'read-only, END-based overlap, no external indexing','downstream_new_format_tested':False,'scientific_caller_changed':False}
(out/'results.json').write_text(json.dumps(report,indent=2)+'\n');(out/'commands.json').write_text(json.dumps(commands,indent=2)+'\n');print(json.dumps({**report,'results':[{k:v for k,v in x.items() if k!='END_overlap_queries'}|{'queries':len(x['END_overlap_queries'])} for x in results]}))
