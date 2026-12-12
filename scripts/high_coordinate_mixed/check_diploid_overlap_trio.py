"""Cold artificial overlap trio differential; --record-blocker preserves a rejected stage, not acceptance."""
import argparse, hashlib, json, os, subprocess, sys, time
from pathlib import Path
import pysam
p=argparse.ArgumentParser(description=__doc__)
for k in ('binary','jar','output'):p.add_argument('--'+k,type=Path,required=True)
p.add_argument('--record-blocker',action='store_true',help='record a Rust stage rejection; full_chain_exact remains false')
a=p.parse_args();out=a.output.resolve();out.mkdir(exist_ok=False);binary=a.binary.resolve();jar=a.jar.resolve();start=time.monotonic()
sha=lambda p:hashlib.sha256(Path(p).read_bytes()).hexdigest()
# Reuse the existing independent BAM-to-Caller driver and retain its two-sample regression.
cmd=[sys.executable,str(Path(__file__).with_name('check_diploid_overlap_callers.py')),'--enable-deletion','--enable-joint','--binary',str(binary),'--jar',str(jar),'--output',str(out/'pair')]
q=subprocess.run(cmd,capture_output=True,text=True);(out/'pair.log').write_text(q.stdout+q.stderr);assert q.returncode==0,q.stderr
pair=out/'pair';base=json.loads((pair/'results.json').read_text());assert base['full_plain_chain_exact'];ref=pair/'ref.fa'
with pysam.FastaFile(str(ref)) as f:genome=f.fetch('chr1')
header={'HD':{'VN':'1.6','SO':'coordinate'},'SQ':[{'SN':'chr1','LN':len(genome)}],'RG':[{'ID':'ref','SM':'C','PL':'ILLUMINA'}]}
with pysam.AlignmentFile(str(out/'C.bam'),'wb',header=header) as dst:
 for i in range(8):
  for replicate in range(2):
   read=pysam.AlignedSegment();read.query_name=f'ref{i}_{replicate}';read.flag=0;read.reference_id=0;read.reference_start=330+i;read.mapping_quality=60;read.cigartuples=[(0,185)];read.query_sequence=genome[330+i:515+i];read.query_qualities=[40]*185;read.set_tag('RG','ref');dst.write(read)
pysam.index(str(out/'C.bam'))
r={'complete':False,'full_chain_exact':False,'pair_regression_exact':True,'binary_sha256':sha(binary),'jar_sha256':sha(jar),'inputs':{'C.bam':sha(out/'C.bam'),'C.bam.bai':sha(out/'C.bam.bai'),'pair_results':sha(pair/'results.json')},'commands':{},'comparisons':{},'orders':{},'source_hashes':{str(f.relative_to(out)):sha(f) for f in [ref,pair/'ref.fa.fai',pair/'ref.dict',pair/'A.bam',pair/'A.bam.bai',pair/'B.bam',pair/'B.bam.bai',out/'C.bam',out/'C.bam.bai']}}
def save():r['seconds']=time.monotonic()-start;(out/'results.json').write_text(json.dumps(r,indent=2)+'\n')
def run(label,cmd):
 q=subprocess.run(cmd,capture_output=True,text=True,env=os.environ|({'PATH':''} if cmd[0]==str(binary) else {}));(out/(label+'.log')).write_text(q.stdout+q.stderr);r['commands'][label]={'argv':cmd,'exit':q.returncode,'stderr':q.stderr if q.returncode else None};save();return q

def rows(path):return [l for l in path.read_text().splitlines() if not l.startswith('#')]
def compare(label,rust,broad):
 x,y=rows(rust),rows(broad);head=lambda p:next(l for l in p.read_text().splitlines() if l.startswith('#CHROM'))
 first=next(({'line':i+1,'Rust':u,'Broad':v}for i,(u,v)in enumerate(zip(x,y))if u!=v),None)
 if first is None and len(x)!=len(y):first={'count_difference':[len(x),len(y)]}
 r['comparisons'][label]={'counts':[len(x),len(y)],'exact':x==y and head(rust)==head(broad),'first_difference':first,'sample_header_equal':head(rust)==head(broad)};save();return r['comparisons'][label]['exact']
java=['java','-Xmx512m','-jar',str(jar)]
for engine,prefix in [('Broad',java),('Rust',[str(binary)])]:
 target=out/(engine+'.C.g.vcf');cmd=prefix+['HaplotypeCaller','-R',str(ref),'-I',str(out/'C.bam'),'-L','chr1:300-610','-ERC','GVCF','-O',str(target),'--create-output-variant-index','false']
 if engine=='Rust':cmd+=['--rust-experimental','true','--rust-reference-only','true']
 q=run(engine+'-C-Caller',cmd);assert q.returncode==0,(engine,q.stderr)
assert compare('C-Caller',out/'Rust.C.g.vcf',out/'Broad.C.g.vcf')
for order in ['ABC','CBA']:
 r['orders'][order]={}
 for engine,prefix in [('Broad',java),('Rust',[str(binary)])]:
  target=out/(order+'.'+engine+'.merged.g.vcf');inputs=[out/(engine+'.C.g.vcf') if s=='C' else pair/(s+'.'+engine+'.g.vcf') for s in order]
  cmd=prefix+['CombineGVCFs','-R',str(ref)]+sum([['-V',str(f)]for f in inputs],[])+['-O',str(target),'--create-output-variant-index','false']
  if engine=='Rust':cmd+=['--rust-experimental','true','--rust-input-mode','rust-pair','--rust-single-deletion','true','--rust-three-sample','true']
  q=run(order+'-'+engine+'-Combine',cmd)
  if q.returncode:
   assert engine=='Rust' and not target.exists();r['orders'][order]['first_blocker']=q.stderr.strip();continue
  if engine=='Rust':assert compare(order+'-Combine',target,out/(order+'.Broad.merged.g.vcf'))
  final=out/(order+'.'+engine+'.final.vcf');cmd=prefix+['GenotypeGVCFs','-R',str(ref),'-V',str(target),'-O',str(final),'--create-output-variant-index','false']
  if engine=='Rust':cmd+=['--rust-experimental','true','--rust-input-mode','rust-pair','--rust-single-deletion','true','--rust-three-sample','true']
  q=run(order+'-'+engine+'-Genotype',cmd)
  if q.returncode:
   assert engine=='Rust' and not final.exists();r['orders'][order]['first_blocker']=q.stderr.strip();continue
  if engine=='Rust':assert compare(order+'-Genotype',final,out/(order+'.Broad.final.vcf'))
  r['orders'][order][engine]={'merge_rows':len(rows(target)),'final_rows':rows(final)};save()
assert all(sha(out/name)==digest for name,digest in r['source_hashes'].items())
r['full_chain_exact']=all(r['comparisons'].get(o+'-Genotype',{}).get('exact',False)for o in ['ABC','CBA']);r['complete']=True;r['record_blocker']=a.record_blocker;save();assert r['full_chain_exact'] or a.record_blocker, 'Rust trio not accepted; rerun with --record-blocker only to retain diagnostic evidence';print(json.dumps({'comparisons':r['comparisons'],'orders':r['orders'],'full_chain_exact':r['full_chain_exact']}))
