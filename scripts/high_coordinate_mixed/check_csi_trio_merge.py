"""Complete Rust BGZF+CSI association/replay input; not random-access merging."""
import argparse,concurrent.futures,hashlib,json,os,subprocess
from pathlib import Path
p=argparse.ArgumentParser()
for n in ('fixture','bundles','plain-merge','oracle','bin-dir','indexer','output'):p.add_argument('--'+n,type=Path,required=True)
a=p.parse_args();f=a.fixture.resolve();b=a.bin_dir.resolve();o=a.oracle.resolve();m=a.plain_merge.resolve();bundles=a.bundles.resolve();out=a.output.resolve();out.mkdir(exist_ok=False)
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
for root,manifest in [(f,'input-sha256.json'),(f,'sha256.json'),(o,'sha256.json')]:
 for name,digest in json.loads((root/manifest).read_text()).items():
  with (root/name).open('rb') as h:assert hashlib.file_digest(h,'sha256').hexdigest()==digest
for result in json.loads((bundles/'results.json').read_text())['results']:
 for name,digest in result['hashes'].items():assert sha(bundles/result['sample']/name)==digest
parts={'TWO':['snps',str(f/'TWO.bam'),str(bundles/'TWO/sample.g.vcf.gz')],'REF':['covered',str(f/'REF.bam'),str(bundles/'REF/sample.g.vcf.gz')],'EMPTY6':['empty',str(o/'EMPTY6.bam'),str(bundles/'EMPTY6/sample.g.vcf.gz')]}
prefix=[str(b/'check_absolute_empty_trio_merge_dev'),'--csi',str(f/'ref.fa'),'artificialHigh','536871312','536872312'];commands=[]
def run(cmd,label):
 commands.append(cmd);r=subprocess.run(cmd,capture_output=True,text=True,env=os.environ|{'PATH':''});(out/(label+'.log')).write_text(r.stdout+r.stderr);return r
rows=lambda p:[l for l in p.read_text().splitlines() if not l.startswith('#')]
def positive(order):
 label='-'.join(order);dest=out/(label+'.g.vcf');cmd=prefix+sum([parts[s] for s in order],[])+[str(dest)];r=run(cmd,label);assert r.returncode==0,r.stderr;assert 'full reference audits: 1' in r.stderr
 assert dest.read_bytes()==(m/(label+'.g.vcf')).read_bytes();assert rows(dest)==rows(o/(label+'.g.vcf'));assert len(rows(dest))==41
 old=sha(dest);r=run(cmd,label+'-exists');assert r.returncode!=0 and sha(dest)==old
 return {'order':order,'full_plain_bytes_equal':True,'Broad_rows_exact':41,'audits':1,'sha256':old}
orders=[('TWO','REF','EMPTY6'),('EMPTY6','TWO','REF'),('REF','EMPTY6','TWO')]
with concurrent.futures.ThreadPoolExecutor(max_workers=3) as pool:results=list(pool.map(positive,orders))
# Duplicate sample has its own genuine Rust product bound to its independently
# generated empty BAM, retained by the prior merge acceptance.
dup=out/'duplicate';r=run([str(b/'check_absolute_empty_six_dev'),'--output-csi-bundle',str(a.indexer.resolve()),str(f/'ref.fa'),str(m/'duplicate.bam'),'artificialHigh:536871312-536872312',str(dup)],'duplicate-caller');assert r.returncode==0,r.stderr
cases=[]
for label in ['wrong-csi','truncated','CRC','missing-csi','ambiguous']:
 d=out/label;d.mkdir();v=d/'sample.g.vcf.gz';source=bundles/'EMPTY6/sample.g.vcf.gz';v.write_bytes(source.read_bytes());idx=Path(str(v)+'.csi');idx.write_bytes(Path(str(source)+'.csi').read_bytes())
 if label=='wrong-csi':idx.write_bytes((bundles/'REF/sample.g.vcf.gz.csi').read_bytes())
 if label=='truncated':v.write_bytes(v.read_bytes()[:-28])
 if label=='CRC':
  data=bytearray(v.read_bytes());size=int.from_bytes(data[16:18],'little')+1;data[size-8]^=1;v.write_bytes(data)
 if label=='missing-csi':idx.unlink()
 if label=='ambiguous':Path(str(v)+'.tbi').write_bytes(b'placeholder')
 cases.append((label,['empty',str(o/'EMPTY6.bam'),str(v)],'536871312'))
cases.extend([('duplicate',['empty',str(m/'duplicate.bam'),str(dup/'sample.g.vcf.gz')],'536871312'),('wrong-product',['empty',str(o/'EMPTY6.bam'),str(bundles/'REF/sample.g.vcf.gz')],'536871312'),('wrong-window',parts['EMPTY6'],'536871313')])
def negative(case):
 label,part,start=case;dest=out/(label+'.must-not-exist');cmd=prefix.copy();cmd[4]=start;cmd+=parts['TWO']+parts['REF']+part+[str(dest)];r=run(cmd,label);assert r.returncode!=0 and not dest.exists();return label,r.stderr.strip()
with concurrent.futures.ThreadPoolExecutor(max_workers=3) as pool:neg=dict(pool.map(negative,cases))
assert 'duplicate sample' in neg['duplicate']
assert 'input-bound replay' in neg['wrong-product']
report={'results':results,'negatives':neg,'reader':'full bounded sequential BGZF decode; CSI record-span/chunk association, not random access','END':'all blocks including empty complete block decoded and validated against reference and replay','CSI_identity':'layout alone does not establish content identity or arbitrary query correctness','public_CLI_changed':False,'scientific_model_changed':False}
(out/'results.json').write_text(json.dumps(report,indent=2)+'\n');(out/'commands.json').write_text(json.dumps(commands,indent=2)+'\n');print(json.dumps(report))
