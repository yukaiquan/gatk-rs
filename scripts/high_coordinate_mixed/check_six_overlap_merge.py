"""Exact-replayed artificial overlap merge; Broad is comparison only."""
import argparse,concurrent.futures,hashlib,json,os,subprocess
from pathlib import Path
p=argparse.ArgumentParser(description=__doc__)
for n in ('fixture','deletion','baseline','binary','output'):p.add_argument('--'+n,type=Path,required=True)
a=p.parse_args();b=a.baseline.resolve();o=a.output.resolve();o.mkdir(exist_ok=False)
def sha(p):
 with p.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
r=json.loads((b/'results.json').read_text());assert sha(a.fixture/'ref.fa')==r['reference_sha256']
for n,h in r['hashes'].items():assert sha(b/n)==h,n
rows=lambda p:[l for l in p.read_text().splitlines() if not l.startswith('#')]
commands={};orders=[['SIXDEL','SPAN_SNP'],['SPAN_SNP','SIXDEL']]
def cmd(order,target):
 c=[str(a.binary.resolve()),str((a.fixture/'ref.fa').resolve()),'artificialHigh','536871812','536872312']
 for n in order:c += [('deletion' if n=='SIXDEL' else 'snp'),str((a.deletion/'SIXDEL.bam').resolve() if n=='SIXDEL' else b/'SPAN_SNP.bam'),str(b/(n+'.rust.g.vcf'))]
 return c+[str(target)]
def run(job):
 label,c=job;commands[label]=c;q=subprocess.run(c,capture_output=True,text=True,env=os.environ|{'PATH':''});(o/(label+'.log')).write_text(q.stdout+q.stderr);return q
jobs=[('-'.join(order),cmd(order,o/('-'.join(order)+'.g.vcf'))) for order in orders];results=[]
with concurrent.futures.ThreadPoolExecutor(max_workers=2) as pool:qs=list(pool.map(run,jobs))
for (label,c),q in zip(jobs,qs):
 assert q.returncode==0,q.stderr;assert 'full reference audits: 1' in q.stderr
 x=rows(Path(c[-1]));y=rows(b/(label+'.broad.g.vcf'));diff=[(i,u,v) for i,(u,v) in enumerate(zip(x,y)) if u!=v];(o/(label+'.diff.json')).write_text(json.dumps(diff,indent=2)+'\n');assert len(x)==len(y)==30 and not diff
 overlap=next(l.split('\t') for l in x if l.split('\t')[1]=='536872082');i=overlap[8].split(':').index('PL');assert overlap[4]=='C,*,<NON_REF>' and all(len(s.split(':')[i].split(','))==84 for s in overlap[9:])
 before=sha(Path(c[-1]));qq=run((label+'-existing',c));assert qq.returncode!=0 and sha(Path(c[-1]))==before
 results.append({'order':label,'exact_rows':len(x),'overlap_ALT':overlap[4],'PL_widths':[84,84],'full_reference_audits':1,'sha256':before})
jobs=[]
original=(b/'SPAN_SNP.rust.g.vcf').read_text()
for label,text in [('source',original.replace('gatk-rust-absolute-hexaploid-snp-development-v1','unknown')),('late-END',original.replace('END=536872312','END=536872311')),('PL',original.replace('581,38,8,0,8,38,581','580,38,8,0,8,38,581'))]:
 assert text!=original;f=o/(label+'.input');f.write_text(text);c=cmd(orders[0],o/(label+'.absent'));c[10]=str(f);jobs.append((label,c))
c=cmd(orders[0],o/'wrong-bam.absent');c[9]=c[6];jobs.append(('wrong-bam',c))
c=cmd(orders[0],o/'duplicate-role.absent');c[8:11]=c[5:8];jobs.append(('duplicate-role',c))
with concurrent.futures.ThreadPoolExecutor(max_workers=2) as pool:qs=list(pool.map(run,jobs))
neg={}
for (label,c),q in zip(jobs,qs):assert q.returncode!=0 and not Path(c[-1]).exists();neg[label]=q.stderr.strip()
report={'results':results,'negatives':neg,'public_CLI_changed':False,'final_genotype_changed_or_tested':False,'scientific_formula_changed':False,'transport':'plain','PATH':'empty'}
(o/'commands.json').write_text(json.dumps(commands,indent=2)+'\n');(o/'results.json').write_text(json.dumps(report,indent=2)+'\n');print(json.dumps(report))
