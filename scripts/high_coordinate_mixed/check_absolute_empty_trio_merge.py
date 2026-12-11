"""Exact three-order Rust product merge versus locked independent Broad only as oracle."""
import argparse,concurrent.futures,hashlib,json,os,subprocess
from pathlib import Path
import pysam
p=argparse.ArgumentParser()
for n in ('fixture','caller','empty','oracle','bin-dir','output'):p.add_argument('--'+n,type=Path,required=True)
a=p.parse_args();f=a.fixture.resolve();c=a.caller.resolve();e=a.empty.resolve();o=a.oracle.resolve();b=a.bin_dir.resolve();out=a.output.resolve();out.mkdir(exist_ok=False)
for root,m in [(f,'input-sha256.json'),(f,'sha256.json'),(o,'sha256.json')]:
 for n,h in json.loads((root/m).read_text()).items():
  with (root/n).open('rb') as stream:assert hashlib.file_digest(stream,'sha256').hexdigest()==h
parts={'TWO':['snps',str(f/'TWO.bam'),str(c/'TWO.g.vcf')],'REF':['covered',str(f/'REF.bam'),str(c/'REF.g.vcf')],'EMPTY6':['empty',str(o/'EMPTY6.bam'),str(e/'empty.g.vcf')]}
prefix=[str(b/'check_absolute_empty_trio_merge_dev'),str(f/'ref.fa'),'artificialHigh','536871312','536872312'];commands=[]
def run(cmd,label):
 commands.append(cmd);r=subprocess.run(cmd,capture_output=True,text=True,env=os.environ|{'PATH':''});(out/(label+'.log')).write_text(r.stdout+r.stderr);return r
rows=lambda p:[l for l in p.read_text().splitlines() if not l.startswith('#')]
def positive(order):
 label='-'.join(order);dest=out/(label+'.g.vcf');cmd=prefix+sum([parts[s] for s in order],[])+[str(dest)];r=run(cmd,label);assert r.returncode==0,r.stderr;assert 'full reference audits: 1' in r.stderr
 x,y=rows(dest),rows(o/(label+'.g.vcf'));assert x==y,next(((i,u,v) for i,(u,v) in enumerate(zip(x,y)) if u!=v),('length',len(x),len(y)))
 with pysam.VariantFile(str(dest)) as h:
  assert list(h.header.samples)==['EMPTY6','REF','TWO'];records=list(h)
  for r in records:
   z=r.samples['EMPTY6'];assert len(z['GT'])==6 and all(v is None for v in z['GT']);assert z['DP']==0 and all(v==0 for v in z['PL']);assert len(z['PL'])==(7 if r.alts==('<NON_REF>',) else 28)
 old=dest.read_bytes();r=run(cmd,label+'-existing');assert r.returncode!=0 and dest.read_bytes()==old
 return {'order':order,'exact_rows':len(x),'audits':1,'empty_PL_reference':7,'empty_PL_SNP':28,'sample_order':['EMPTY6','REF','TWO']}
orders=[('TWO','REF','EMPTY6'),('EMPTY6','TWO','REF'),('REF','EMPTY6','TWO')]
with concurrent.futures.ThreadPoolExecutor(max_workers=3) as pool:results=list(pool.map(positive,orders))
# Duplicate name has its own real Rust empty product, so rejection is not a fake header shortcut.
with pysam.AlignmentFile(str(o/'EMPTY6.bam'),'rb') as h:header=h.header.to_dict()
header['RG'][0]['SM']='REF'
with pysam.AlignmentFile(str(out/'duplicate.bam'),'wb',header=header):pass
pysam.index('-c',str(out/'duplicate.bam'))
r=run([str(b/'check_absolute_empty_six_dev'),str(f/'ref.fa'),str(out/'duplicate.bam'),'artificialHigh:536871312-536872312',str(out/'duplicate.g.vcf')],'duplicate-caller');assert r.returncode==0,r.stderr
changed=out/'changed.g.vcf';changed.write_text((e/'empty.g.vcf').read_text().replace('END=536872312','END=536872311'))
cases=[]
for label,custom,start in [('duplicate-sample',['empty',str(out/'duplicate.bam'),str(out/'duplicate.g.vcf')],'536871312'),('wrong-receipt',['empty',str(o/'EMPTY6.bam'),str(changed)],'536871312'),('wrong-BAM',['empty',str(f/'REF.bam'),str(e/'empty.g.vcf')],'536871312'),('wrong-window',parts['EMPTY6'],'536871313')]:
 cmd=prefix.copy();cmd[3]=start;dest=out/(label+'.must-not-exist');cmd+=parts['TWO']+parts['REF']+custom+[str(dest)];cases.append((label,cmd,dest))
def negative(case):
 label,cmd,dest=case;r=run(cmd,label);assert r.returncode!=0 and not dest.exists();return label,r.stderr.strip()
with concurrent.futures.ThreadPoolExecutor(max_workers=3) as pool:neg=dict(pool.map(negative,cases))
assert 'duplicate sample' in neg['duplicate-sample']
report={'cases':results,'negatives':neg,'Rust_inputs':'actual persisted Rust Caller products, BAM/CSI-bound exact replay','Broad_used_only_for_comparison':True,'genotype_tested':False,'output':'plain gVCF','default_CLI_changed':False}
(out/'results.json').write_text(json.dumps(report,indent=2)+'\n');(out/'commands.json').write_text(json.dumps(commands,indent=2)+'\n');print(json.dumps(report))
