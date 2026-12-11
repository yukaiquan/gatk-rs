"""Independent plain insertion final calls from persisted real Rust merge."""
import argparse,concurrent.futures,hashlib,json,os,subprocess
from pathlib import Path
import pysam
p=argparse.ArgumentParser(description=__doc__)
for n in ('merge','oracle','binary','output'):p.add_argument('--'+n,type=Path,required=True)
a=p.parse_args();m=a.merge.resolve();oracle=a.oracle.resolve();o=a.output.resolve();o.mkdir(exist_ok=False)
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
saved=json.loads((m/'commands.json').read_text());old=json.loads((m/'results.json').read_text());truth=json.loads((oracle/'results.json').read_text());commands={}
for r in old['orders']:assert sha(m/('-'.join(r['order'])+'.g.vcf'))==r['sha256']
for r in truth:assert sha(oracle/('-'.join(r['order'])+'.vcf'))==r['sha256']
def command(label,target):
 c=saved[label].copy();c[0]=str(a.binary.resolve());c[-1]=str(m/(label+'.g.vcf'));c.append(str(target));return c
def run(label,c):
 commands[label]=c;q=subprocess.run(c,capture_output=True,text=True,env=os.environ|{'PATH':''});(o/(label+'.log')).write_text(q.stdout+q.stderr);return q
def rows(p):return [s for s in p.read_text().splitlines() if not s.startswith('#')]
def canonical(row):
 c=row.split('\t');c[7]=';'.join(sorted(c[7].split(';')));return c
labels=['-'.join(r['order']) for r in old['orders']]
def positive(label):
 target=o/(label+'.vcf');c=command(label,target);q=run(label,c);assert q.returncode==0,q.stderr
 actual=rows(target);expected=rows(oracle/(label+'.vcf'));diff={'Rust':actual,'Broad':expected,'fields_equal':list(map(canonical,actual))==list(map(canonical,expected))};(o/(label+'.comparison.json')).write_text(json.dumps(diff,indent=2)+'\n');assert diff['fields_equal'],diff
 assert 'full reference audits: 1' in q.stderr
 with pysam.VariantFile(str(target)) as v:rs=list(v)
 assert len(rs)==1 and rs[0].stop==rs[0].pos and '*' not in rs[0].alts and '<NON_REF>' not in rs[0].alts
 assert all(len(s['PL'])==7 for s in rs[0].samples.values())
 before=sha(target);q=run(label+'-exists',c);assert q.returncode!=0 and sha(target)==before
 return {'order':label,'all_fields_equal':True,'literal_rows_equal':actual==expected,'rows':actual,'sha256':before,'one_reference_audit':True,'PL_widths':[len(s['PL']) for s in rs[0].samples.values()],'extra_neighbor_or_star_records':0}
with concurrent.futures.ThreadPoolExecutor(max_workers=2) as pool:results=list(pool.map(positive,labels))
base=command(labels[0],o/'unused');text=Path(base[-2]).read_text();jobs=[]
for name,t in [('truncated',text[:-80]),('PL',text.replace('516,38,8,0','515,38,8,0')),('false-source',text.replace('gatkrs-offline-mixed-merge-development','unknown'))]:
 bad=o/(name+'.input');bad.write_text(t);c=base.copy();c[-2]=str(bad);c[-1]=str(o/(name+'.vcf'));jobs.append((name,c))
c=base.copy();c[9]=c[6];c[-1]=str(o/'wrong-bam.vcf');jobs.append(('wrong-bam',c))
c=base.copy();c[4]=str(int(c[4])-1);c[-1]=str(o/'wrong-window.vcf');jobs.append(('wrong-window',c))
def negative(job):
 name,c=job;q=run(name,c);assert q.returncode!=0 and not Path(c[-1]).exists();return name,q.stderr.strip()
with concurrent.futures.ThreadPoolExecutor(max_workers=2) as pool:neg=dict(pool.map(negative,jobs))
report={'results':results,'negative':neg,'HTSlib':pysam.__samtools_version__,'empty_PATH':True,'public_CLI_changed':False,'compression_changed':False,'source':'persisted Rust merge, exact raw input replay, Broad comparison only'}
(o/'results.json').write_text(json.dumps(report,indent=2)+'\n');(o/'commands.json').write_text(json.dumps(commands,indent=2)+'\n');print(json.dumps(report))
