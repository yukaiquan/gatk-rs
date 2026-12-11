"""Exact raw-BAM replay, real Rust inputs, Broad comparison only."""
import argparse,json,hashlib,subprocess,os
from pathlib import Path
import pysam
p=argparse.ArgumentParser()
for n in ('fixture','binary','output'):p.add_argument('--'+n,type=Path,required=True)
a=p.parse_args();f=a.fixture.resolve();out=a.output.resolve();out.mkdir(exist_ok=False)
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
r=json.loads((f/'results.json').read_text())
for group in ['input_hashes','oracle_hashes']:
 for name,h in r[group].items():assert sha(f/name)==h
commands=[]
def cmd(order,target):return [str(a.binary.resolve()),'--rust-distinct-replay-v1',str(f/'ref.fa'),'artificialLow','900','1400']+sum([['2',str(f/(s+'.bam')),str(f/(s+'.rust.g.vcf'))] for s in order],[])+[str(target)]
def run(c,label):
 commands.append(c);r=subprocess.run(c,env=os.environ|{'PATH':''},capture_output=True,text=True);(out/(label+'.log')).write_text(r.stdout+r.stderr);return r
rows=lambda p:[x for x in p.read_text().splitlines() if not x.startswith('#')]
results=[]
for order in [('ALT1','ALT2'),('ALT2','ALT1')]:
 label='-'.join(order);target=out/(label+'.g.vcf');c=cmd(order,target);q=run(c,label);assert q.returncode==0,q.stderr
 actual=rows(target);expected=rows(f/(label+'.broad.g.vcf'));diff=[(x,y) for x,y in zip(actual,expected) if x!=y];(out/(label+'.diff.json')).write_text(json.dumps(diff,indent=2)+'\n');assert len(actual)==len(expected) and not diff
 with pysam.VariantFile(str(target)) as h:records=list(h);assert len(records)==len(actual)
 before=sha(target);q=run(c,label+'-exists');assert q.returncode!=0 and sha(target)==before
 results.append({'order':order,'rows':len(actual),'byte_equal':True,'variant':[x for x in actual if x.split('\t')[4]!='<NON_REF>'],'sha256':before})
cases=[]
for label in ['source','late-END','PL']:
 t=(f/'ALT1.rust.g.vcf').read_text()
 if label=='source':t=t.replace('##source=gatk-rust-isolated-snp-development','##source=HaplotypeCaller')
 if label=='late-END':t=t.replace('END=1400','END=1399')
 if label=='PL':t=t.replace('581,0,581,626,626,1253','582,0,581,626,626,1253')
 assert t!=(f/'ALT1.rust.g.vcf').read_text();bad=out/(label+'.g.vcf');bad.write_text(t);c=cmd(('ALT1','ALT2'),out/(label+'.absent'));c[8]=str(bad);cases.append((label,c))
c=cmd(('ALT1','ALT2'),out/'wrong-bam.absent');c[7]=str(f/'ALT2.bam');cases.append(('wrong-bam',c))
c=cmd(('ALT1','ALT1'),out/'duplicate.absent');cases.append(('duplicate',c))
c=cmd(('ALT1','ALT2'),out/'window.absent');c[5]='1399';cases.append(('window',c))
neg={}
for label,c in cases:
 q=run(c,label);assert q.returncode!=0 and not Path(c[-1]).exists();neg[label]=q.stderr.strip()
report={'results':results,'negatives':neg,'public_CLI_changed':False,'final_genotyping_verified':False,'provenance':'exact raw BAM/reference replay, not trusted label','input_mode':'bounded plain low-coordinate diploid pair','reference_scans':'Caller replays and Session retain existing independent audits; no one-scan claim'}
(out/'results.json').write_text(json.dumps(report,indent=2)+'\n');(out/'commands.json').write_text(json.dumps(commands,indent=2)+'\n');print(json.dumps(report))
