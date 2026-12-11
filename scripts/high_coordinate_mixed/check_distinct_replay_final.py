"""Real Rust persisted distinct-ALT merge finalization; independent Broad comparison."""
import argparse,json,hashlib,subprocess,os
from pathlib import Path
import pysam
p=argparse.ArgumentParser()
for n in ('fixture','merge','binary','output'):p.add_argument('--'+n,type=Path,required=True)
a=p.parse_args();f=a.fixture.resolve();m=a.merge.resolve();out=a.output.resolve();out.mkdir(exist_ok=False)
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
manifest=json.loads((f/'results.json').read_text())
for group in ['input_hashes','oracle_hashes']:
 for name,h in manifest[group].items():assert sha(f/name)==h
for r in json.loads((m/'results.json').read_text())['results']:assert sha(m/('-'.join(r['order'])+'.g.vcf'))==r['sha256']
commands=[]
def cmd(order,target):return [str(a.binary.resolve()),'--rust-distinct-replay-v1',str(f/'ref.fa'),'artificialLow','900','1400',str(m/('-'.join(order)+'.g.vcf'))]+sum([['2',str(f/(s+'.bam')),str(f/(s+'.rust.g.vcf'))] for s in order],[])+[str(target)]
def run(c,label):
 commands.append(c);r=subprocess.run(c,env=os.environ|{'PATH':''},capture_output=True,text=True);(out/(label+'.log')).write_text(r.stdout+r.stderr);return r
rows=lambda p:[x for x in p.read_text().splitlines() if not x.startswith('#')]
def fields(x):
 f=x.split('\t');f[7]=dict(k.split('=',1) for k in f[7].split(';'));return f
results=[]
for order in [('ALT1','ALT2'),('ALT2','ALT1')]:
 label='-'.join(order);target=out/(label+'.vcf');c=cmd(order,target);r=run(c,label);assert r.returncode==0,r.stderr
 actual=rows(target);expected=rows(f/(label+'.broad.vcf'));diff=[(x,y) for x,y in zip(actual,expected) if fields(x)!=fields(y)];(out/(label+'.diff.json')).write_text(json.dumps(diff,indent=2)+'\n');assert len(actual)==len(expected)==1 and not diff
 with pysam.VariantFile(str(target)) as h:assert len(list(h))==1
 before=sha(target);r=run(c,label+'-exists');assert r.returncode!=0 and before==sha(target)
 results.append({'order':order,'all_fields_equal':True,'rows':actual,'sha256':before})
cases=[]
for label in ['late-END','PL','sample']:
 t=(m/'ALT1-ALT2.g.vcf').read_text()
 if label=='late-END':t=t.replace('END=1400','END=1399')
 if label=='PL':t=t.replace('581,626,1253,0,626,581','582,626,1253,0,626,581')
 if label=='sample':t=t.replace('\tALT2\n','\tALT1\n')
 assert t!=(m/'ALT1-ALT2.g.vcf').read_text();bad=out/(label+'.g.vcf');bad.write_text(t);c=cmd(('ALT1','ALT2'),out/(label+'.absent'));c[6]=str(bad);cases.append((label,c))
c=cmd(('ALT1','ALT2'),out/'wrong-bam.absent');c[8]=str(f/'ALT2.bam');cases.append(('wrong-bam',c))
c=cmd(('ALT1','ALT2'),out/'wrong-receipt.absent');c[9]=str(f/'ALT2.rust.g.vcf');cases.append(('wrong-receipt',c))
c=cmd(('ALT1','ALT2'),out/'window.absent');c[5]='1399';cases.append(('window',c))
neg={}
for label,c in cases:
 r=run(c,label);assert r.returncode!=0 and not Path(c[-1]).exists();neg[label]=r.stderr.strip()
report={'results':results,'negatives':neg,'public_CLI_changed':False,'scientific_formula_changed':False,'transport':'plain only','source':'actual persisted Rust merge plus exact original BAM replay; Broad only comparison'}
(out/'results.json').write_text(json.dumps(report,indent=2)+'\n');(out/'commands.json').write_text(json.dumps(commands,indent=2)+'\n');print(json.dumps(report))
