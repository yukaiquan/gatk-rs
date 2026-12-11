"""Actual Rust insertion/reference replay merge; Broad is comparison only."""
import argparse,concurrent.futures,hashlib,json,os,subprocess
from pathlib import Path
import pysam
p=argparse.ArgumentParser(description=__doc__)
for n in ('fixture','caller','insertion','oracle','binary','output'):p.add_argument('--'+n,type=Path,required=True)
a=p.parse_args();o=a.output.resolve();o.mkdir(exist_ok=False);b=a.caller.resolve();ins=a.insertion.resolve();oracle=a.oracle.resolve()
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
locked=json.loads((b/'results.json').read_text())
for n,h in locked['hashes'].items():assert sha(b/n)==h
assert sha(ins/'SIXINS.rust.g.vcf')==json.loads((ins/'results.json').read_text())['sha256']
ref=a.fixture.resolve()/'ref.fa'
with ref.open('rb') as f:assert hashlib.file_digest(f,'sha256').hexdigest()=='f3515e4ddd1dcd2856b20d8e2548ed319cb4eeab856cdc6a46a80992da02ad95'
orders=[('SIXINS','INSREF'),('INSREF','SIXINS')];commands={}
products={'SIXINS':['insertion',str(b/'SIXINS.bam'),str(ins/'SIXINS.rust.g.vcf')],'INSREF':['reference',str(b/'INSREF.bam'),str(b/'INSREF.rust.g.vcf')]}
def command(order,target):return [str(a.binary.resolve()),str(ref),'artificialHigh','536871812','536872312']+sum((products[s] for s in order),[])+[str(target)]
def run(label,c):
 commands[label]=c;q=subprocess.run(c,capture_output=True,text=True,env=os.environ|{'PATH':''});(o/(label+'.log')).write_text(q.stdout+q.stderr);return q
rows=lambda p:[s for s in p.read_text().splitlines() if not s.startswith('#')]
truth=json.loads((oracle/'results.json').read_text())
for r in truth:assert sha(oracle/('-'.join(r['order'])+'.g.vcf'))==r['sha256']
def positive(order):
 label='-'.join(order);target=o/(label+'.g.vcf');c=command(order,target);q=run(label,c);assert q.returncode==0,q.stderr
 actual=rows(target);expected=rows(oracle/(label+'.g.vcf'));diff=[{'index':i,'Rust':r,'Broad':b} for i,(r,b) in enumerate(zip(actual,expected)) if r!=b]
 (o/(label+'.comparison.json')).write_text(json.dumps({'Rust_rows':len(actual),'Broad_rows':len(expected),'differences':diff},indent=2)+'\n');assert actual==expected,diff[:1]
 assert 'full reference audits: 1' in q.stderr
 with pysam.VariantFile(str(target)) as v:records=list(v)
 variants=[r for r in records if r.alts!=('<NON_REF>',)];assert len(variants)==1
 anchor=variants[0];assert anchor.stop==anchor.pos and all('*' not in r.alts for r in records)
 following=next(r for r in records if r.pos==anchor.pos+1);assert following.alts==('<NON_REF>',)
 assert all(x.stop+1==y.pos for x,y in zip(records,records[1:]))
 before=sha(target);q=run(label+'-existing',c);assert q.returncode!=0 and sha(target)==before
 return {'order':order,'exact_rows':len(actual),'anchor':anchor.pos,'next_reference':following.pos,'star_rows':0,'PL_widths':[len(s['PL']) for s in anchor.samples.values()],'sha256':before,'audits':1}
with concurrent.futures.ThreadPoolExecutor(max_workers=2) as pool:result=list(pool.map(positive,orders))
base=command(orders[0],o/'never');original=Path(base[7]).read_text();jobs=[]
for name,text in [('source',original.replace('gatk-rust-absolute-six-insertion-development-v1','gatk-rust-absolute-six-deletion-development-v1')),('truncated',original[:-80]),('PL',original.replace('516,38,8,0','515,38,8,0'))]:
 bad=o/(name+'.input');bad.write_text(text);c=base.copy();c[7]=str(bad);c[-1]=str(o/(name+'.g.vcf'));jobs.append((name,c))
c=base.copy();c[9]=str(b/'SIXINS.bam');c[-1]=str(o/'wrong-bam.g.vcf');jobs.append(('wrong-bam',c))
c=base.copy();c[8:11]=c[5:8];c[-1]=str(o/'duplicate-role.g.vcf');jobs.append(('duplicate-role',c))
def negative(job):
 name,c=job;q=run(name,c);assert q.returncode!=0 and not Path(c[-1]).exists();return name,q.stderr.strip()
with concurrent.futures.ThreadPoolExecutor(max_workers=2) as pool:neg=dict(pool.map(negative,jobs))
report={'orders':result,'negative':neg,'HTSlib':pysam.__samtools_version__,'empty_PATH':True,'public_CLI_changed':False,'Genotype_tested':False}
(o/'commands.json').write_text(json.dumps(commands,indent=2)+'\n');(o/'results.json').write_text(json.dumps(report,indent=2)+'\n');print(json.dumps(report))
