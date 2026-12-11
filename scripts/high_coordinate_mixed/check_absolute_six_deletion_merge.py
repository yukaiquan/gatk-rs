"""Real input-bound Rust six-ploid deletion/reference merge; Broad comparison only."""
import argparse,hashlib,json,subprocess,os
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import pysam
p=argparse.ArgumentParser(description=__doc__)
for n in ('fixture','deletion','baseline','binary','output'):p.add_argument('--'+n,type=Path,required=True)
a=p.parse_args();w=a.fixture.resolve();d=a.deletion.resolve();b=a.baseline.resolve();o=a.output.resolve()
def sha(p):
 with p.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
locked=json.loads((b/'results.json').read_text());assert sha(w/'ref.fa')==locked['reference_sha256'];assert sha(d/'SIXDEL.bam')==locked['original_deletion_BAM_sha256']
for n,h in locked['hashes'].items():assert sha(b/n)==h,n
for n,h in json.loads((d/'results.json').read_text())['artifacts_sha256'].items():assert sha(d/n)==h,n
o.mkdir(exist_ok=False);commands={}
products={'SIXDEL':['deletion',str(d/'SIXDEL.bam'),str(b/'SIXDEL.rust.g.vcf')],'SIXREF':['reference',str(b/'SIXREF.bam'),str(b/'SIXREF.rust.g.vcf')]}
def cmd(order,target):return [str(a.binary.resolve()),str(w/'ref.fa'),'artificialHigh','536871812','536872312',*products[order[0]],*products[order[1]],str(target)]
def run(label,c):
 r=subprocess.run(c,env=os.environ|{'PATH':''},capture_output=True,text=True);(o/(label+'.log')).write_text(r.stdout+r.stderr);return c,r
rows=lambda p:[s for s in p.read_text().splitlines() if not s.startswith('#')]
orders=[('SIXDEL','SIXREF'),('SIXREF','SIXDEL')];results=[]
with ThreadPoolExecutor(max_workers=2) as pool:
 jobs=[('-'.join(order),cmd(order,o/('-'.join(order)+'.g.vcf'))) for order in orders]
 for (label,c),(c,r) in zip(jobs,pool.map(lambda j:run(*j),jobs)):
  commands[label]=c;assert r.returncode==0,r.stderr;assert r.stderr.strip()=='full reference audits: 1'
  target=Path(c[-1]);x,y=rows(target),rows(b/(label+'.broad.g.vcf'));diffs=[(i,a,b) for i,(a,b) in enumerate(zip(x,y)) if a!=b]
  (o/(label+'.diff.json')).write_text(json.dumps(diffs,indent=2)+'\n');assert len(x)==len(y) and not diffs
  with pysam.VariantFile(str(target)) as f:
   records=list(f);star=[r for r in records if '*' in (r.alts or ())];assert len(star)==1
   assert all(len(s['GT'])==6 for r in records for s in r.samples.values())
   assert all(len(s['PL'])==28 for s in star[0].samples.values())
  before=sha(target);_,q=run(label+'-exists',c);assert q.returncode!=0 and sha(target)==before
  results.append({'order':label,'rows_byte_exact':len(x),'star_POS':star[0].pos,'star_row':str(star[0]).strip(),'sha256':before})
jobs=[]
text=(b/'SIXDEL.rust.g.vcf').read_text()
for label,changed in [('source',text.replace('gatk-rust-absolute-six-deletion-development-v1','unverified-source')),('late-END',text.replace('END=536872312','END=536872311'))]:
 assert changed!=text;p=o/(label+'.input.g.vcf');p.write_text(changed);c=cmd(orders[0],o/(label+'.absent'));c[7]=str(p);jobs.append((label,c))
c=cmd(orders[0],o/'wrong-bam.absent');c[6]=str(b/'SIXREF.bam');jobs.append(('wrong-bam',c))
c=cmd(orders[0],o/'duplicate-role.absent');c[8:11]=c[5:8];jobs.append(('duplicate-role',c))
c=cmd(orders[0],o/'wrong-window.absent');c[4]='536872311';jobs.append(('wrong-window',c))
c=cmd(orders[0],o/'wrong-reference.absent');c[1]=str(w.parent.parent/'same-alt-low'/'ref.fa');jobs.append(('wrong-reference',c))
neg={}
with ThreadPoolExecutor(max_workers=2) as pool:
 for (label,_),(c,r) in zip(jobs,pool.map(lambda j:run(*j),jobs)):
  commands[label]=c;assert r.returncode!=0 and not r.stdout and not Path(c[-1]).exists();neg[label]=r.stderr.strip()
(o/'commands.json').write_text(json.dumps(commands,indent=2)+'\n')
report={'results':results,'negatives':neg,'audit_runs_per_merge':1,'HTSlib':pysam.__samtools_version__,'runtime_PATH':'empty','existing_outputs_unchanged':True,'public_CLI_changed':False,'Genotype_tested':False,'transport':'plain only'}
(o/'results.json').write_text(json.dumps(report,indent=2)+'\n');print(json.dumps(report))
