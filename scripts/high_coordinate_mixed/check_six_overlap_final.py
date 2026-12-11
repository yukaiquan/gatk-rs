"""Final overlap fields computed only from persisted Rust merge plus source replay."""
import argparse,concurrent.futures,hashlib,json,os,subprocess
from pathlib import Path
import pysam
p=argparse.ArgumentParser(description=__doc__)
for n in ('merge','baseline','binary','output'):p.add_argument('--'+n,type=Path,required=True)
a=p.parse_args();m=a.merge.resolve();b=a.baseline.resolve();o=a.output.resolve();o.mkdir(exist_ok=False)
def sha(p):
 with p.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
for n,h in json.loads((b/'results.json').read_text())['hashes'].items():assert sha(b/n)==h,n
report=json.loads((m/'results.json').read_text())
for row in report['results']:assert sha(m/(row['order']+'.g.vcf'))==row['sha256']
saved=json.loads((m/'commands.json').read_text());commands={};labels=['SIXDEL-SPAN_SNP','SPAN_SNP-SIXDEL']
def cmd(label,target):
 c=saved[label].copy();c[0]=str(a.binary.resolve());c[-1:]=[str(m/(label+'.g.vcf')),str(target)];return c
def run(job):
 label,c=job;commands[label]=c;q=subprocess.run(c,capture_output=True,text=True,env=os.environ|{'PATH':''});(o/(label+'.log')).write_text(q.stdout+q.stderr);return q
rows=lambda p:[l for l in p.read_text().splitlines() if not l.startswith('#')]
def canonical(l):
 c=l.split('\t');c[7]=';'.join(sorted(c[7].split(';')));return c
jobs=[(l,cmd(l,o/(l+'.vcf'))) for l in labels]
with concurrent.futures.ThreadPoolExecutor(max_workers=2) as pool:qs=list(pool.map(run,jobs))
results=[]
for (label,c),q in zip(jobs,qs):
 assert q.returncode==0,q.stderr;assert 'full reference audits: 1' in q.stderr
 target=Path(c[-1]);x=rows(target);y=rows(b/(label+'.final.vcf'))
 (o/(label+'.comparison.json')).write_text(json.dumps({'Rust':x,'Broad':y},indent=2)+'\n')
 assert list(map(canonical,x))==list(map(canonical,y))
 with pysam.VariantFile(str(target)) as f:
  rs=list(f);assert len(rs)==2 and rs[1].alts==('C','*')
  assert all(len(s['PL'])==28 for s in rs[1].samples.values())
  results.append({'order':label,'all_fields_equal':True,'data_rows':x,'full_reference_audits':1,'sha256':sha(target)})
 old=target.read_bytes();q=run((label+'-existing',c));assert q.returncode!=0 and target.read_bytes()==old
jobs=[];original=(m/(labels[0]+'.g.vcf')).read_text()
for label,text in [('late-END',original.replace('END=536872312','END=536872311')),('star',original.replace('C,*,<NON_REF>','C,A,<NON_REF>')),('PL',original.replace('517,529,543,562','517,529,543')),('source',original.replace('gatkrs-offline-mixed-merge-development','unverified'))]:
 assert text!=original;p=o/(label+'.input');p.write_text(text);c=cmd(labels[0],o/(label+'.absent'));c[-2]=str(p);jobs.append((label,c))
c=cmd(labels[0],o/'wrong-bam.absent');c[9]=c[6];jobs.append(('wrong-bam',c))
c=cmd(labels[0],o/'duplicate-role.absent');c[8:11]=c[5:8];jobs.append(('duplicate-role',c))
with concurrent.futures.ThreadPoolExecutor(max_workers=2) as pool:qs=list(pool.map(run,jobs))
negative={}
for (label,c),q in zip(jobs,qs):assert q.returncode!=0 and not Path(c[-1]).exists();negative[label]=q.stderr.strip()
r={'results':results,'negative':negative,'HTSlib':pysam.__samtools_version__,'PATH':'empty','transport':'plain','public_CLI_changed':False,'scientific_formula_changed':False,'input':'persisted actual Rust merge, exact original BAM/CSI and Caller replay; Broad comparison only'}
(o/'results.json').write_text(json.dumps(r,indent=2)+'\n');(o/'commands.json').write_text(json.dumps(commands,indent=2)+'\n');print(json.dumps(r))
