"""Restricted cis two-SNP Combine acceptance and phase rejection regression."""
import argparse,hashlib,json,os,subprocess,time
from pathlib import Path
import pysam
p=argparse.ArgumentParser(description=__doc__)
for n in ('fixture','shared-case','reference-sample','binary','jar','output'):p.add_argument('--'+n,type=Path,required=True)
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
 x,y=rows(out/(label+'.Rust.g.vcf')),rows(out/(label+'.Broad.g.vcf'));assert x==y
 report['comparisons'][label+'-Caller']={'rows':len(x),'byte_equal':True};save()
for order in [('A','R'),('R','A')]:
 tag='-'.join(order)
 for impl,prefix in [('Broad',java),('Rust',[str(binary)])]:
  target=out/(tag+'.'+impl+'.g.vcf');extra=['--rust-experimental','true','--rust-input-mode','rust-pair'] if impl=='Rust' else []
  cmd=prefix+['CombineGVCFs','-R',str(f/'ref.fa')]+sum([['-V',str(out/(s+'.'+impl+'.g.vcf'))] for s in order],[])+['-O',str(target),'--create-output-variant-index','false']+extra
  assert run(tag+'-'+impl+'-Combine',cmd,impl=='Rust').returncode==0
 x,y=rows(out/(tag+'.Rust.g.vcf')),rows(out/(tag+'.Broad.g.vcf'));report['comparisons'][tag+'-Combine']={'rows':[len(x),len(y)],'byte_equal':x==y,'first_difference':next(({'row':i+1,'Rust':u,'Broad':v} for i,(u,v) in enumerate(zip(x,y)) if u!=v),None)};save();assert x==y and len(x)==24
 with pysam.VariantFile(str(out/(tag+'.Rust.g.vcf'))) as v:assert len(list(v))==24
 before=sha(out/(tag+'.Rust.g.vcf'));q=run(tag+'-existing',cmd,True);assert q.returncode and sha(out/(tag+'.Rust.g.vcf'))==before
original=(out/'A.Rust.g.vcf').read_text()
report['negative']={}
for label in ('missing-PGT','contradictory-PGT','wrong-anchor','missing-phase-declaration','unknown-source','short-PL','homozygous-phase'):
 lines=original.splitlines();seen=0
 for i,line in enumerate(lines):
  if label=='missing-phase-declaration' and line.startswith('##FORMAT=<ID=PS,'):lines[i]='';continue
  if label=='unknown-source' and line.startswith('##source='):lines[i]='##source=unknown';continue
  if line.startswith('#') or not line:continue
  c=line.split('\t')
  if c[4]=='<NON_REF>':continue
  seen+=1
  if seen!=2:continue
  keys=c[8].split(':');values=c[9].split(':');sample=dict(zip(keys,values))
  if label=='missing-PGT':keys.remove('PGT')
  elif label=='contradictory-PGT':sample['PGT']='1|0'
  elif label=='wrong-anchor':sample['PS']=str(int(sample['PS'])+1)
  elif label=='short-PL':sample['PL']=','.join(sample['PL'].split(',')[:-1])
  elif label=='homozygous-phase':sample['PGT']=sample['GT']='1|1'
  c[8]=':'.join(keys);c[9]=':'.join(sample[k] for k in keys);lines[i]='\t'.join(c)
 bad=out/(label+'.input.g.vcf');bad.write_text('\n'.join(l for l in lines if l)+'\n');dest=out/(label+'.output.g.vcf')
 cmd=[str(binary),'CombineGVCFs','-R',str(f/'ref.fa'),'-V',str(bad),'-V',str(out/'R.Rust.g.vcf'),'-O',str(dest),'--create-output-variant-index','false','--rust-experimental','true','--rust-input-mode','rust-pair']
 q=run(label,cmd,True);assert q.returncode==2 and not dest.exists();report['negative'][label]=q.stderr.strip();save()
report['scope']='Only cis shared two-SNP plus reference Combine; no Genotype change or run.';save()
print(json.dumps({'comparisons':report['comparisons'],'negative':report['negative'],'seconds':report['seconds']},indent=2))
