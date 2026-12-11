"""Installed experimental overlap Caller: fresh oracle, metadata/shape negatives, no downstream."""
import argparse,hashlib,json,subprocess,os,time
from pathlib import Path
import pysam
p=argparse.ArgumentParser(description=__doc__)
for n in ('case','fixture','binary','jar','reference-product','output'):p.add_argument('--'+n,type=Path,required=True)
a=p.parse_args();case=a.case.resolve();f=a.fixture.resolve();binary=a.binary.resolve();out=a.output.resolve();sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest();lock=json.loads((case/'results.json').read_text());assert lock['complete'] and sha(a.jar)==lock['binary_hashes']['jar'];out.mkdir(exist_ok=False);start=time.monotonic();r={'complete':False,'commands':{},'cases':{},'negative':{},'binary_sha256':sha(binary),'jar_sha256':sha(a.jar)}
def save():r['seconds']=time.monotonic()-start;(out/'results.json').write_text(json.dumps(r,indent=2)+'\n')
def run(n,cmd):
 cmd=list(map(str,cmd));r['commands'][n]=cmd;q=subprocess.run(cmd,text=True,capture_output=True,env=os.environ|({'PATH':''} if cmd[0]==str(binary) else {}));(out/(n+'.log')).write_text(q.stdout+q.stderr);save();return q
rows=lambda p:[l for l in p.read_text().splitlines() if not l.startswith('#')]
for c in ('agree','conflict','variable-quality','nonoverlap'):
 bam=case/(c+'.bam');assert sha(bam)==lock['cases'][c]['bam_sha256'];common=['HaplotypeCaller','-R',f/'ref.fa','-I',bam,'-L','artificialHigh:900-1400','-ERC','GVCF','--create-output-variant-index','false'];b=out/(c+'.Broad.g.vcf');x=out/(c+'.Rust.g.vcf');assert run(c+'-Broad',['java','-Xmx512m','-jar',a.jar.resolve()]+common+['-O',b]).returncode==0
 cmd=[binary]+common+['--rust-experimental','true','-O',x];assert run(c+'-Rust',cmd).returncode==0
 r['cases'][c]={'bam_sha256':sha(bam),'Rust':rows(x),'Broad':rows(b),'equal':rows(x)==rows(b)};save();assert r['cases'][c]['equal']
 expected='gatk-rust-'+('nonoverlapping' if c=='nonoverlap' else 'overlapping')+'-paired-snp-development-v1';assert [l for l in x.read_text().splitlines() if l.startswith('##source=')]==['##source='+expected]
 with pysam.VariantFile(str(x)) as v:assert len(list(v))==len(rows(x))
 before=sha(x);assert run(c+'-existing',cmd).returncode==2 and sha(x)==before
base=r['commands']['agree-Rust']
def reject(label,cmd,dest):
 q=run(label,cmd);r['negative'][label]={'code':q.returncode,'error':q.stderr.strip()};save();assert q.returncode!=0 and not dest.exists()
for mode in ('default','bundle','sidecar','truncated'):
 cmd=base.copy();dest=out/(mode+'.g.vcf');cmd[cmd.index('-O')+1]=str(dest)
 if mode=='default':i=cmd.index('--rust-experimental');del cmd[i:i+2]
 if mode=='bundle':i=cmd.index('--create-output-variant-index');del cmd[i:i+2];cmd+=['--rust-output-bundle','CSI']
 if mode=='sidecar':Path(str(dest)+'.csi').write_bytes(b'preserve')
 if mode=='truncated':bad=out/'truncated.bam';bad.write_bytes((case/'agree.bam').read_bytes()[:50]);cmd[cmd.index('-I')+1]=str(bad)
 reject(mode,cmd,dest)
 if mode=='sidecar':assert Path(str(dest)+'.csi').read_bytes()==b'preserve'
for mode in ('mate-position','late-flag','orphan','nonstandard-cigar','mixed-geometry','mixed-unpaired','outside-quality'):
 with pysam.AlignmentFile(str(case/'agree.bam')) as b:header=b.header;reads=list(b)
 if mode=='mate-position':reads[-1].next_reference_start+=1
 if mode=='late-flag':reads[-1].flag|=256
 if mode=='orphan':reads.pop()
 if mode=='nonstandard-cigar':reads[-1].cigartuples=[(0,109),(4,1)]
 if mode=='mixed-unpaired':reads[-1].flag=16
 if mode=='outside-quality':q=list(reads[-1].query_qualities);q[-1]=41;reads[-1].query_qualities=q
 if mode=='mixed-geometry':
  name=reads[-1].query_name;left=next(x for x in reads if x.query_name==name and x.is_read1);right=next(x for x in reads if x.query_name==name and x.is_read2);right.reference_start=left.reference_end+10;left.next_reference_start=right.reference_start;span=right.reference_end-left.reference_start;left.template_length=span;right.template_length=-span
 reads.sort(key=lambda x:(x.reference_start,x.query_name,x.flag));bad=out/(mode+'.bam')
 with pysam.AlignmentFile(str(bad),'wb',header=header) as b:
  for x in reads:b.write(x)
 pysam.index(str(bad));cmd=base.copy();dest=out/(mode+'.g.vcf');cmd[cmd.index('-I')+1]=str(bad);cmd[cmd.index('-O')+1]=str(dest);reject(mode,cmd,dest)
# Downstream admission now has its own fresh-oracle regression in check_overlap_combine.py.
r['reference_product_sha256']=sha(a.reference_product)
assert not [p for p in out.iterdir() if p.name.startswith('.')];r['complete']=True;save()
