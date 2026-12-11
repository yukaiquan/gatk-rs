"""Actual Broad/Rust Caller differential and bounded-shape rejection controls."""
import argparse, hashlib, json, os, subprocess, time
from pathlib import Path
import pysam
p=argparse.ArgumentParser(description=__doc__)
for n in ('fixture','evidence','binary','jar','output'):p.add_argument('--'+n,type=Path,required=True)
p.add_argument('--development',action='store_true')
a=p.parse_args();out=a.output.resolve();out.mkdir(exist_ok=False);f=a.fixture.resolve();report={'development':a.development,'cases':{},'negative':{}};started=time.monotonic()
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
locks=json.loads(Path(__file__).with_name('caller-cold-sha256.json').read_text())
for n,h in locks['inputs'].items():assert sha(f/n)==h
assert sha(a.jar)=='882e180707e0e6887885853fc486fa54098620fe9a80bdcdaaa655c7e3861365'
def rust(bam,dest,extra=None):
 cmd=[str(a.binary.resolve())]
 if a.development:cmd += [str(bam),str(f/'ref.fa'),'artificialHigh:900-1400',str(dest)]
 else:cmd += ['HaplotypeCaller','-R',str(f/'ref.fa'),'-I',str(bam),'-L','artificialHigh:900-1400','-ERC','GVCF','--create-output-variant-index','false','--rust-experimental','true','-O',str(dest)]
 if extra:cmd+=extra
 q=subprocess.run(cmd,capture_output=True,text=True,env=os.environ|{'PATH':''});return q,cmd
def rows(path):return [x for x in path.read_text().splitlines() if not x.startswith('#')]
for key,d in [('cis','public-shared-snps-v1'),('trans','public-trans-control-v1'),('unlinked','public-unlinked-control-v1')]:
 case=a.evidence.resolve()/d;m=json.loads((case/'results.json').read_text())
 for n,h in m['input_sha256'].items():assert sha(case/n)==h
 bam=case/'shared.bam';broad=out/(key+'.Broad.g.vcf');dest=out/(key+'.Rust.g.vcf')
 cmd=['java','-Xmx512m','-jar',str(a.jar.resolve()),'HaplotypeCaller','-R',str(f/'ref.fa'),'-I',str(bam),'-L','artificialHigh:900-1400','-ERC','GVCF','--create-output-variant-index','false','-O',str(broad)]
 q=subprocess.run(cmd,capture_output=True,text=True);(out/(key+'.Broad.log')).write_text(q.stdout+q.stderr);assert q.returncode==0,q.stderr
 q,rcmd=rust(bam,dest);assert q.returncode==0,q.stderr
 x,y=rows(dest),rows(broad);r={'rows':[len(x),len(y)],'equal':x==y,'first_difference':next(({'row':i+1,'Rust':u,'Broad':v} for i,(u,v) in enumerate(zip(x,y)) if u!=v),None),'Broad_command':cmd,'Rust_command':rcmd,'BAM_sha256':sha(bam)};report['cases'][key]=r
 (out/'results.json').write_text(json.dumps(report,indent=2)+'\n');assert x==y
 assert y==m['runs']['Broad']['rows'],'new Broad differs from frozen historical data rows'
 with pysam.VariantFile(str(dest)) as v:assert sum(1 for _ in v)==24
 before=sha(dest);q,_=rust(bam,dest);assert q.returncode==2 and sha(dest)==before
 r['no_clobber']=True
# All negatives derived from same artificial BAM; no oracle records are modified.
source=a.evidence.resolve()/'public-shared-snps-v1/shared.bam'
for label in ('third-snp','subset','mixed-cigar','partial-coverage','low-quality'):
 bam=out/(label+'.bam')
 with pysam.AlignmentFile(str(source)) as src,pysam.AlignmentFile(str(bam),'wb',header=src.header) as dst,pysam.FastaFile(str(f/'ref.fa')) as ref:
  changed=0
  for r in src:
   seq=list(r.query_sequence);quality=r.query_qualities;p1,p2=1168,1178
   alt=seq[p1-r.reference_start]!=ref.fetch(r.reference_name,p1,p1+1)
   if label=='third-snp' and alt:
    p3=p2+10;seq[p3-r.reference_start]=next(c for c in 'ACGT' if c!=ref.fetch(r.reference_name,p3,p3+1))
   if label=='subset' and alt:
    if changed%2==0:seq[p2-r.reference_start]=ref.fetch(r.reference_name,p2,p2+1)
    changed+=1
   if label=='mixed-cigar':r.cigartuples=[(0,55),(1,1),(0,54)]
   if label=='partial-coverage' and changed==0:
    n=p1-r.reference_start+1;seq=seq[:n];quality=quality[:n];r.cigartuples=[(0,n)];changed+=1
   if label=='low-quality':quality=type(quality)('B',[10]*len(quality))
   r.query_sequence=''.join(seq);r.query_qualities=quality
   for tag in ('MD','NM'):
    if r.has_tag(tag):r.set_tag(tag,None)
   dst.write(r)
 pysam.index(str(bam));dest=out/(label+'.g.vcf');q,cmd=rust(bam,dest)
 report['negative'][label]={'status':q.returncode,'error':q.stderr.strip(),'output':dest.exists(),'command':cmd,'BAM_sha256':sha(bam)}
 (out/'results.json').write_text(json.dumps(report,indent=2)+'\n');assert q.returncode==2 and not dest.exists(),label
bad=out/'corrupt.bam';bad.write_bytes(b'invalid BAM');dest=out/'corrupt.g.vcf';q,_=rust(bad,dest);assert q.returncode==2 and not dest.exists();report['negative']['corrupt']={'status':q.returncode,'error':q.stderr.strip()}
if not a.development:
 dest=out/'default.g.vcf';cmd=[str(a.binary.resolve()),'HaplotypeCaller','-R',str(f/'ref.fa'),'-I',str(source),'-L','artificialHigh:900-1400','-ERC','GVCF','--create-output-variant-index','false','-O',str(dest)]
 q=subprocess.run(cmd,capture_output=True,text=True);assert q.returncode==1 and not dest.exists();report['default_rejected']=True;report['default_error_code']=q.returncode
report['seconds']=time.monotonic()-started
(out/'results.json').write_text(json.dumps(report,indent=2)+'\n');print(json.dumps({'cases':{k:v['equal'] for k,v in report['cases'].items()},'negative':{k:v['status'] for k,v in report['negative'].items()},'seconds':report['seconds']}))
