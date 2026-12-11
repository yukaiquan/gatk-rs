"""Rust-native compression/index publication; HTSlib only reads existing output."""
import argparse,concurrent.futures,gzip,hashlib,json,os,subprocess
from pathlib import Path
import pysam
p=argparse.ArgumentParser()
for n in ('fixture','caller','downstream','bin-dir','indexer','output','empty','oracle','merge'):p.add_argument('--'+n,type=Path,required=True)
a=p.parse_args();f=a.fixture.resolve();c=a.caller.resolve();d=a.downstream.resolve();b=a.bin_dir.resolve();out=a.output.resolve();out.mkdir(exist_ok=False)
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
for m in ['input-sha256.json','sha256.json']:
 for n,h in json.loads((f/m).read_text()).items():
  with (f/n).open('rb') as x:assert hashlib.file_digest(x,'sha256').hexdigest()==h
commands=[]
parts={'TWO':['snps',str(f/'TWO.bam'),str(c/'TWO.g.vcf')],'REF':['covered',str(f/'REF.bam'),str(c/'REF.g.vcf')],'EMPTY6':['empty',str(a.oracle.resolve()/'EMPTY6.bam'),str(a.empty.resolve()/'empty.g.vcf')]}
for n,h in json.loads((a.oracle/'sha256.json').read_text()).items():
 with (a.oracle/n).open('rb') as x:assert hashlib.file_digest(x,'sha256').hexdigest()==h
def cmd(order,target,bundle=True):
 label='-'.join(order)
 return [str(b/'check_absolute_empty_trio_genotype_dev')]+(['--output-csi-bundle',str(a.indexer.resolve())] if bundle else [])+[str(f/'ref.fa'),'artificialHigh','536871312','536872312',str(a.merge.resolve()/(label+'.g.vcf'))]+sum([parts[s] for s in order],[])+[str(target)]
def run(command,label):
 commands.append(command);r=subprocess.run(command,capture_output=True,text=True,env=os.environ|{'PATH':''});(out/(label+'.log')).write_text(r.stdout+r.stderr);return r
EOF=bytes.fromhex('1f8b08040000000000ff0600424302001b0003000000000000000000')
def check(target,order):
 assert sorted(x.name for x in target.iterdir())==['final.vcf.gz','final.vcf.gz.csi']
 v=target/'final.vcf.gz';assert v.read_bytes().endswith(EOF);text=gzip.decompress(v.read_bytes());expected=(d/('-'.join(order)+'.vcf')).read_bytes();assert text==expected
 with pysam.VariantFile(str(v)) as h:
  assert list(h.header.samples)==['EMPTY6','REF','TWO'];rs=list(h)
  for r in rs:
   assert r.samples['EMPTY6']['GT']==(None,)*6 and r.info['AN']==12
 def normalized(line):
  x=line.split('\t');x[7]=dict(t.split('=',1) for t in x[7].split(';'));return x
 rows=lambda t:[l for l in t.splitlines() if not l.startswith('#')]
 assert list(map(normalized,rows(text.decode())))==list(map(normalized,rows((a.oracle/('-'.join(order)+'.vcf')).read_text())))
 qs=[]
 with pysam.VariantFile(str(v)) as h:
  for pos in [536871311,536871312,536871611,536871612,536871613,536871900,536872080,536872081,536872082,536872312,536872313]:
   got=[str(r) for r in h.fetch('artificialHigh',pos-1,pos)];want=[str(r) for r in rs if r.start<pos and r.stop>=pos];assert got==want;qs.append([pos,len(got)])
  whole=[str(r) for r in h.fetch('artificialHigh',536871311,536872312)];assert whole==list(map(str,rs));qs.append(['whole',len(whole)])
 return {'order':order,'decoded_bytes_equal':True,'records':len(rs),'EOF':True,'HTSlib_queries':qs,'hashes':{x.name:sha(x) for x in target.iterdir()}}
def positive(order):
 label='-'.join(order);target=out/label;r=run(cmd(order,target),label);assert r.returncode==0,r.stderr;assert 'full reference audits: 1' in r.stderr
 report=check(target,order);before=report['hashes'];r=run(cmd(order,target),label+'-existing');assert r.returncode!=0;assert before=={x.name:sha(x) for x in target.iterdir()};return report
with concurrent.futures.ThreadPoolExecutor(max_workers=3) as pool:results=list(pool.map(positive,[('TWO','REF','EMPTY6'),('EMPTY6','TWO','REF'),('REF','EMPTY6','TWO')]))
# Both contenders compute independently. Exactly one directory is published.
target=out/'race';order=('TWO','REF','EMPTY6')
with concurrent.futures.ThreadPoolExecutor(max_workers=2) as pool:
 jobs=[pool.submit(run,cmd(order,target),'race-'+str(i)) for i in range(2)];status=[j.result().returncode for j in jobs]
assert sum(x==0 for x in status)==1;check(target,order)
plain=out/'plain.vcf';r=run(cmd(order,plain,False),'plain');assert r.returncode==0 and plain.read_bytes()==(d/'TWO-REF-EMPTY6.vcf').read_bytes()
neg={}
for label in ['late-input','indexer-failure']:
 target=out/label;command=cmd(order,target)
 if label=='late-input':
  bad=out/'bad.g.vcf';bad.write_bytes((a.merge/'TWO-REF-EMPTY6.g.vcf').read_bytes()[:-100]);command[7]=str(bad)
 else:
  command[2]='/bin/false'
 r=run(command,label);assert r.returncode!=0 and not target.exists();neg[label]=r.stderr.strip()
assert not any(x.name.startswith('.gatk-dev-csi-') for x in out.iterdir())
report={'results':results,'negatives':neg,'race_status':status,'race_complete_pair':True,'plain_unchanged':True,'staging_residue':False,'PATH':'empty','native_indexer':a.indexer.name,'HTSlib':'read/query only; never writes or indexes in this test'}
(out/'results.json').write_text(json.dumps(report,indent=2)+'\n');(out/'commands.json').write_text(json.dumps(commands,indent=2)+'\n');print(json.dumps(report))
