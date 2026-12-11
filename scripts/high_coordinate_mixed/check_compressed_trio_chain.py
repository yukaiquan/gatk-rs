"""Native compressed Caller -> merge -> independent final, fixed artificial trio."""
import argparse,concurrent.futures,gzip,hashlib,json,os,subprocess
from pathlib import Path
import pysam
p=argparse.ArgumentParser()
for n in ('fixture','bundles','oracle','plain-merge','plain-final','bin-dir','indexer','output'):p.add_argument('--'+n,type=Path,required=True)
a=p.parse_args();f=a.fixture.resolve();bundles=a.bundles.resolve();o=a.oracle.resolve();b=a.bin_dir.resolve();out=a.output.resolve();out.mkdir(exist_ok=False)
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
for root,manifest in [(f,'input-sha256.json'),(f,'sha256.json'),(o,'sha256.json')]:
 for name,digest in json.loads((root/manifest).read_text()).items():
  with (root/name).open('rb') as h:assert hashlib.file_digest(h,'sha256').hexdigest()==digest
for r in json.loads((bundles/'results.json').read_text())['results']:
 for n,h in r['hashes'].items():assert sha(bundles/r['sample']/n)==h
parts={'TWO':['snps',str(f/'TWO.bam'),str(bundles/'TWO/sample.g.vcf.gz')],'REF':['covered',str(f/'REF.bam'),str(bundles/'REF/sample.g.vcf.gz')],'EMPTY6':['empty',str(o/'EMPTY6.bam'),str(bundles/'EMPTY6/sample.g.vcf.gz')]}
commands=[]
def command(stage,order,target,merged=None,indexer=None):
 return [str(b/('check_absolute_empty_trio_'+stage+'_dev')),'--output-csi-bundle',str(indexer or a.indexer.resolve()),'--csi',str(f/'ref.fa'),'artificialHigh','536871312','536872312']+([str(merged)] if stage=='genotype' else [])+sum([parts[s] for s in order],[])+[str(target)]
def run(cmd,label):
 commands.append(cmd);r=subprocess.run(cmd,capture_output=True,text=True,env=os.environ|{'PATH':''});(out/(label+'.log')).write_text(r.stdout+r.stderr);return r
rows=lambda text:[x for x in text.splitlines() if not x.startswith('#')]
def fields(row):
 x=row.split('\t');x[7]=dict(t.split('=',1) for t in x[7].split(';'));return x
EOF=bytes.fromhex('1f8b08040000000000ff0600424302001b0003000000000000000000')
def check(target,stage,order):
 name='sample.g.vcf.gz' if stage=='merge' else 'final.vcf.gz';v=target/name
 assert sorted(x.name for x in target.iterdir())==[name,name+'.csi'];assert v.read_bytes().endswith(EOF)
 decoded=gzip.decompress(v.read_bytes());suffix='.g.vcf' if stage=='merge' else '.vcf';label='-'.join(order)
 plain=(a.plain_merge if stage=='merge' else a.plain_final)/(label+suffix);assert decoded==plain.read_bytes()
 actual=rows(decoded.decode());expected=rows((o/(label+suffix)).read_text());assert len(actual)==len(expected)==(41 if stage=='merge' else 2)
 assert (actual==expected if stage=='merge' else list(map(fields,actual))==list(map(fields,expected)))
 with pysam.VariantFile(str(v)) as h:
  records=list(h);assert list(h.header.samples)==['EMPTY6','REF','TWO']
  if stage=='genotype':
   for r in records:assert r.info['AN']==12 and r.samples['EMPTY6']['GT']==(None,)*6
 ranges={(536871311,536871311),(536872313,536872313),(536871312,536872312),(536871700,536871900)}
 for r in records:
  for pos in (r.pos-1,r.pos,(r.pos+r.stop)//2,r.stop,r.stop+1):ranges.add((pos,pos))
  ranges.add((r.stop-1,r.stop+1))
 with pysam.VariantFile(str(v)) as h:
  for lo,hi in sorted(ranges):
   assert [str(r) for r in h.fetch('artificialHigh',lo-1,hi)]==[str(r) for r in records if r.pos<=hi and r.stop>=lo]
 return {'rows':len(records),'plain_whole_bytes_equal':True,'Broad_fields_equal':True,'END_queries':len(ranges),'hashes':{x.name:sha(x) for x in target.iterdir()}}
orders=[('TWO','REF','EMPTY6'),('EMPTY6','TWO','REF'),('REF','EMPTY6','TWO')]
def positive(order):
 label='-'.join(order);result={'order':order}
 merged=out/(label+'-merge')
 for stage in ['merge','genotype']:
  target=merged if stage=='merge' else out/(label+'-final');cmd=command(stage,order,target,merged/'sample.g.vcf.gz');r=run(cmd,label+'-'+stage);assert r.returncode==0,r.stderr;assert 'full reference audits: 1' in r.stderr
  result[stage]=check(target,stage,order);old=result[stage]['hashes'];r=run(cmd,label+'-'+stage+'-exists');assert r.returncode!=0 and old=={x.name:sha(x) for x in target.iterdir()}
 return result
with concurrent.futures.ThreadPoolExecutor(max_workers=3) as pool:results=list(pool.map(positive,orders))
order=orders[0];merged=out/('TWO-REF-EMPTY6-merge/sample.g.vcf.gz')
def race(stage):
 target=out/('race-'+stage)
 with concurrent.futures.ThreadPoolExecutor(max_workers=2) as pool:
  jobs=[pool.submit(run,command(stage,order,target,merged),'race-'+stage+'-'+str(i)) for i in range(2)];status=[j.result().returncode for j in jobs]
 assert sum(x==0 for x in status)==1;check(target,stage,order);return stage,status
with concurrent.futures.ThreadPoolExecutor(max_workers=2) as pool:races=dict(pool.map(race,['merge','genotype']))
cases=[]
for label in ['wrong-csi','CRC','truncated']:
 d=out/label;d.mkdir();v=d/'sample.g.vcf.gz';v.write_bytes(merged.read_bytes());idx=Path(str(v)+'.csi');idx.write_bytes(Path(str(merged)+'.csi').read_bytes())
 if label=='wrong-csi':idx.write_bytes((bundles/'EMPTY6/sample.g.vcf.gz.csi').read_bytes())
 if label=='truncated':v.write_bytes(v.read_bytes()[:-28])
 if label=='CRC':
  raw=bytearray(v.read_bytes());size=int.from_bytes(raw[16:18],'little')+1;raw[size-8]^=1;v.write_bytes(raw)
 cases.append((label,command('genotype',order,out/(label+'.must-not-exist'),v)))
cases.append(('wrong-merge-receipt',command('genotype',order,out/'wrong-merge-receipt.must-not-exist',bundles/'REF/sample.g.vcf.gz')))
cmd=command('genotype',order,out/'wrong-window.must-not-exist',merged);cmd[6]='536871313';cases.append(('wrong-window',cmd))
for stage in ['merge','genotype']:cases.append((stage+'-index-failure',command(stage,order,out/(stage+'-index-failure.must-not-exist'),merged,Path('/bin/false'))))
def negative(case):
 label,cmd=case;r=run(cmd,label);assert r.returncode!=0 and not Path(cmd[-1]).exists();return label,r.stderr.strip()
with concurrent.futures.ThreadPoolExecutor(max_workers=3) as pool:neg=dict(pool.map(negative,cases))
assert 'replay mismatch' in neg['wrong-merge-receipt']
assert not list(out.glob('.gatk-dev-csi-*'))
report={'results':results,'race_status':races,'negatives':neg,'full_reference_audits_per_command':1,'PATH':'empty','HTSlib':'read-only queries; no compression or indexing','input_mode':'complete sequential BGZF + finite CSI layout association, not random access or content identity','staging_residue':False,'public_CLI_changed':False,'scientific_model_changed':False}
(out/'results.json').write_text(json.dumps(report,indent=2)+'\n');(out/'commands.json').write_text(json.dumps(commands,indent=2)+'\n');print(json.dumps(report))
