"""Restricted trans shared-SNP downstream differential from artificial raw BAM."""
import argparse,hashlib,json,os,subprocess,time
from pathlib import Path
import pysam
p=argparse.ArgumentParser(description=__doc__)
for n in ('fixture','shared-case','reference-sample','binary','jar','output'):p.add_argument('--'+n,type=Path,required=True)
p.add_argument('--record-blocker', action='store_true')
a=p.parse_args();out=a.output.resolve();out.mkdir(exist_ok=False);f=a.fixture.resolve();case=a.shared_case.resolve();refsample=a.reference_sample.resolve();binary=a.binary.resolve();jar=a.jar.resolve();started=time.monotonic()
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
locks=json.loads(Path(__file__).with_name('caller-cold-sha256.json').read_text())
for n,h in locks['inputs'].items():assert sha(f/n)==h
m=json.loads((case/'results.json').read_text())
for n,h in m['input_sha256'].items():assert sha(case/n)==h
assert sha(refsample/'FWD.bam')=='6733d7aee95cd7c022b9152bcca1ed955986228c1cd2453cbc5b814bbe009238'
assert sha(jar)=='882e180707e0e6887885853fc486fa54098620fe9a80bdcdaaa655c7e3861365'
java=['java','-Xmx512m','-jar',str(jar)];report={'commands':{},'runs':{},'comparisons':{},'binary_sha256':sha(binary),'input_sha256':{'shared.bam':sha(case/'shared.bam'),'FWD.bam':sha(refsample/'FWD.bam'),'ref.fa':sha(f/'ref.fa')}}
def save():
 report['seconds']=time.monotonic()-started;(out/'results.json').write_text(json.dumps(report,indent=2)+'\n')
def run(label,cmd,rust=False):
 q=subprocess.run(cmd,capture_output=True,text=True,env=os.environ|({'PATH':''} if rust else {}));(out/(label+'.log')).write_text(q.stdout+q.stderr);report['commands'][label]=cmd;report['runs'][label]={'code':q.returncode,'error':q.stderr.strip() if q.returncode else None};save();return q
rows=lambda p:[x for x in p.read_text().splitlines() if not x.startswith('#')]

for label,bam in [('A',case/'shared.bam'),('R',refsample/'FWD.bam')]:
 for impl,prefix in [('Broad',java),('Rust',[str(binary)])]:
  target=out/(label+'.'+impl+'.g.vcf');cmd=prefix+['HaplotypeCaller','-R',str(f/'ref.fa'),'-I',str(bam),'-L','artificialHigh:900-1400','-ERC','GVCF','--create-output-variant-index','false','-O',str(target)]
  if impl=='Rust':cmd+=['--rust-experimental','true']+(['--rust-reference-only','true'] if label=='R' else [])
  assert run(label+'-'+impl+'-Caller',cmd,impl=='Rust').returncode==0
 assert rows(out/(label+'.Rust.g.vcf'))==rows(out/(label+'.Broad.g.vcf'))
 report['comparisons'][label+'-Caller']={'rows':len(rows(out/(label+'.Rust.g.vcf'))),'byte_equal':True};save()
for order in [('A','R'),('R','A')]:
 tag='-'.join(order)
 for impl,prefix in [('Broad',java),('Rust',[str(binary)])]:
  target=out/(tag+'.'+impl+'.g.vcf');extra=['--rust-experimental','true','--rust-input-mode','rust-pair'] if impl=='Rust' else []
  cmd=prefix+['CombineGVCFs','-R',str(f/'ref.fa')]+sum([['-V',str(out/(s+'.'+impl+'.g.vcf'))] for s in order],[])+['-O',str(target),'--create-output-variant-index','false']+extra
  q=run(tag+'-'+impl+'-Combine',cmd,impl=='Rust')
  if q.returncode:
   assert impl=='Rust' and a.record_blocker and not target.exists();continue
  dest=out/(tag+'.'+impl+'.vcf')
  q=run(tag+'-'+impl+'-Genotype',prefix+['GenotypeGVCFs','-R',str(f/'ref.fa'),'-V',str(target),'-O',str(dest),'--create-output-variant-index','false']+extra,impl=='Rust')
  if q.returncode:assert impl=='Rust' and a.record_blocker and not dest.exists()
 for stage,suffix,count in [('Combine','.g.vcf',24),('Genotype','.vcf',2)]:
  rp=out/(tag+'.Rust'+suffix);bp=out/(tag+'.Broad'+suffix)
  if not rp.exists():continue
  x,y=rows(rp),rows(bp);report['comparisons'][tag+'-'+stage]={'rows':[len(x),len(y)],'byte_equal':x==y,'first_difference':next(({'row':i+1,'Rust':u,'Broad':v} for i,(u,v) in enumerate(zip(x,y)) if u!=v),None)};save();assert x==y and len(x)==count
  with pysam.VariantFile(str(rp)) as v:assert len(list(v))==count
if not a.record_blocker:
 report['negative']={}
 original=(out/'A.Rust.g.vcf').read_text()
 for label in ('GT-PGT-conflict','first-reversed','wrong-PID','wrong-PS','missing-phase','homozygous-phase','third-site','late-block'):
  lines=original.splitlines();seen=0
  for i,line in enumerate(lines):
   if line.startswith('#'):continue
   c=line.split('\t')
   if c[4]=='<NON_REF>':
    if label=='late-block' and i==len(lines)-1:c[3]='N';lines[i]='\t'.join(c)
    continue
   seen+=1
   if label=='first-reversed' and seen==1:
    keys=c[8].split(':');values=c[9].split(':');v=dict(zip(keys,values));v['GT']=v['PGT']='1|0';c[9]=':'.join(v[k] for k in keys);lines[i]='\t'.join(c)
   if seen!=2:continue
   keys=c[8].split(':');values=c[9].split(':');v=dict(zip(keys,values))
   if label=='GT-PGT-conflict':v['GT']='0|1'
   elif label=='wrong-PID':v['PID']='wrong_anchor'
   elif label=='wrong-PS':v['PS']=str(int(v['PS'])+1)
   elif label=='missing-phase':v['PGT']='.'
   elif label=='homozygous-phase':v['GT']=v['PGT']='1|1'
   elif label=='third-site':
    extra=c.copy();extra[1]=str(int(c[1])+1);lines[i]=line+'\n'+'\t'.join(extra);continue
   c[9]=':'.join(v[k] for k in keys);lines[i]='\t'.join(c)
  source=out/(label+'.input.g.vcf');source.write_text('\n'.join(lines)+'\n');dest=out/(label+'.output.g.vcf')
  q=run(label,[str(binary),'CombineGVCFs','-R',str(f/'ref.fa'),'-V',str(source),'-V',str(out/'R.Rust.g.vcf'),'-O',str(dest),'--create-output-variant-index','false','--rust-experimental','true','--rust-input-mode','rust-pair'],True)
  assert q.returncode==2 and not dest.exists(),label
  report['negative'][label]=q.stderr.strip();save()
 for tag in ('A-R','R-A'):
  for stage,suffix in [('Combine','.g.vcf'),('Genotype','.vcf')]:
   dest=out/(tag+'.Rust'+suffix);before=sha(dest)
   q=run(tag+'-'+stage+'-existing',report['commands'][tag+'-Rust-'+stage],True)
   assert q.returncode==2 and sha(dest)==before
report['complete']=not a.record_blocker;save()
print(json.dumps(report['comparisons'],indent=2))
