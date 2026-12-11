"""Two-order downstream differential on actual shared-SNP and reference Caller outputs."""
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
  merged=out/(tag+'.'+impl+'.g.vcf');final=out/(tag+'.'+impl+'.vcf')
  extra=['--rust-experimental','true','--rust-input-mode','rust-pair'] if impl=='Rust' else []
  cmd=prefix+['CombineGVCFs','-R',str(f/'ref.fa')]+sum([['-V',str(out/(s+'.'+impl+'.g.vcf'))] for s in order],[])+['-O',str(merged),'--create-output-variant-index','false']+extra
  q=run(tag+'-'+impl+'-Combine',cmd,impl=='Rust')
  if impl=='Rust':
   assert q.returncode==2 and not merged.exists() and not final.exists()
   assert q.stderr.strip()=='ERROR: experimental contributor count or heterozygous genotype contract'
   report['comparisons'][tag+'-Rust']={'first_blocker':'Combine event-count/unphased-GT guard, before source parsing','merge_not_published':True,'Genotype':'not run: no Rust merged output'};save();continue
  assert q.returncode==0
  q=run(tag+'-Broad-Genotype',prefix+['GenotypeGVCFs','-R',str(f/'ref.fa'),'-V',str(merged),'-O',str(final),'--create-output-variant-index','false']);assert q.returncode==0
  for stage,path in [('Combine',merged),('Genotype',final)]:
   data=rows(path)
   with pysam.VariantFile(str(path)) as v:samples=list(v.header.samples);assert len(list(v))==len(data)
   report['comparisons'][tag+'-Broad-'+stage]={'rows':len(data),'samples':samples,'data':data}
  # Existing-target handling must precede any attempt to consume unsupported data.
  existing=out/(tag+'.existing.g.vcf');existing.write_bytes(b'preserve\n')
  rcmd=[str(binary)]+cmd[len(java):];rcmd[rcmd.index('-O')+1]=str(existing);rcmd+=['--rust-experimental','true','--rust-input-mode','rust-pair']
  q=run(tag+'-no-clobber',rcmd,True);assert q.returncode and existing.read_bytes()==b'preserve\n'
  save()
# Check the actual phase/allele-vector contract independently of record order.
for order in [('A','R'),('R','A')]:
 tag='-'.join(order)
 summary=[]
 def variants(path):
  with pysam.VariantFile(str(path)) as v:
   names=list(v.header.samples)
  result={}
  for row in rows(path):
   c=row.split('\t')
   if c[4]=='<NON_REF>':continue
   result[int(c[1])]={'columns':c,'samples':{n:dict(zip(c[8].split(':'),value.split(':'))) for n,value in zip(names,c[9:])}}
  return result
 caller=variants(out/'A.Broad.g.vcf');merged=variants(out/(tag+'.Broad.g.vcf'));final=variants(out/(tag+'.Broad.vcf'))
 assert set(caller)==set(merged)==set(final) and len(final)==2
 for pos,c in caller.items():
  sample=next(iter(c['samples']));cs=c['samples'][sample];ms=merged[pos]['samples'][sample];fs=final[pos]['samples'][sample]
  assert ms['GT']=='.|.' and fs['GT']==cs['GT']
  for key in ('PGT','PID','PS'):assert ms[key]==cs[key]==fs[key]
  assert ms['PL']==cs['PL'] and ms['AD']==cs['AD']
  assert fs['PL'].split(',')==cs['PL'].split(',')[:3] and fs['AD'].split(',')==cs['AD'].split(',')[:2]
  summary.append({'position':pos,'Caller':cs,'Combine':ms,'Genotype':fs,'final_INFO':final[pos]['columns'][7],'final_QUAL':final[pos]['columns'][5]})
 report.setdefault('phase_and_vector_contract',{})[tag]=summary
report['scope']='Broad downstream established; Rust downstream remains rejected before parsing. No fake Rust Genotype run.';save()
print(json.dumps({k:{x:y for x,y in v.items() if x!='data'} for k,v in report['comparisons'].items()},indent=2))
