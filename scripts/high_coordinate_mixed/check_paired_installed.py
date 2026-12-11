"""Installed bounded paired Caller, fresh Broad oracle, no downstream admission."""
import argparse,hashlib,json,os,subprocess,time
from pathlib import Path
import pysam
p=argparse.ArgumentParser(description=__doc__)
for n in ('fixture','first-case','kernel-case','binary','jar','output'):p.add_argument('--'+n,type=Path,required=True)
a=p.parse_args();f=a.fixture.resolve();first=a.first_case.resolve();k=a.kernel_case.resolve();binary=a.binary.resolve();jar=a.jar.resolve();out=a.output.resolve();sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest();lock=json.loads((k/'results.json').read_text());assert lock['complete'];assert sha(jar)==lock['jar_sha256'];out.mkdir(exist_ok=False);start=time.monotonic();r={'complete':False,'commands':{},'runs':{},'comparisons':{},'negative':{},'binary_sha256':sha(binary),'inputs':{},'jar_sha256':sha(jar)}
def save():r['seconds']=time.monotonic()-start;(out/'results.json').write_text(json.dumps(r,indent=2)+'\n')
def run(n,cmd):
 q=subprocess.run(cmd,text=True,capture_output=True,env=os.environ|({'PATH':''} if cmd[0]==str(binary) else {}));r['commands'][n]=cmd;r['runs'][n]={'code':q.returncode,'error':q.stderr if q.returncode else None};(out/(n+'.log')).write_text(q.stdout+q.stderr);save();return q
for name,bam,ref,interval in [('original',first/'paired.bam',f/'ref.fa','artificialHigh:900-1400'),('independent',k/'independent.bam',k/'independent.fa','pairedIndependent:500-950')]:
 assert sha(bam)==lock['inputs'][name]['bam'] and sha(ref)==lock['inputs'][name]['reference'];r['inputs'][name]=lock['inputs'][name];common=['HaplotypeCaller','-R',str(ref),'-I',str(bam),'-L',interval,'-ERC','GVCF','--create-output-variant-index','false'];b=out/(name+'.Broad.g.vcf');x=out/(name+'.Rust.g.vcf');assert run(name+'-Broad',['java','-Xmx512m','-jar',str(jar)]+common+['-O',str(b)]).returncode==0
 cmd=[str(binary)]+common+['--rust-experimental','true','-O',str(x)];assert run(name+'-Rust',cmd).returncode==0
 rows=lambda path:[l for l in path.read_text().splitlines() if not l.startswith('#')];actual=rows(x);expected=rows(b);r['comparisons'][name]={'rows':len(actual),'all_data_equal':actual==expected,'first_difference':next(((i,a,b) for i,(a,b) in enumerate(zip(actual,expected)) if a!=b),None),'actual':actual,'expected':expected};save();assert actual==expected
 sources=[l for l in x.read_text().splitlines() if l.startswith('##source=')];assert sources==['##source=gatk-rust-nonoverlapping-paired-snp-development-v1']
 with pysam.VariantFile(str(x)) as v, pysam.VariantFile(str(b)) as oracle:
  assert list(v.header.samples)==list(oracle.header.samples)
  assert [(n,c.length) for n,c in v.header.contigs.items()]==[(n,c.length) for n,c in oracle.header.contigs.items()]
  records=list(v);assert len(records)==len(actual)
  for record in records:
   for sample in record.samples.values():assert len(sample['PL'])==len(record.alleles)*(len(record.alleles)+1)//2
 before=sha(x);assert run(name+'-existing',cmd).returncode!=0 and sha(x)==before
 for mode in ('default','bundle'):
  bad=cmd.copy();dest=out/(name+'-'+mode+'.g.vcf');bad[bad.index('-O')+1]=str(dest)
  if mode=='default':i=bad.index('--rust-experimental');del bad[i:i+2]
  else:i=bad.index('--create-output-variant-index');del bad[i:i+2];bad+=['--rust-output-bundle','CSI']
  q=run(name+'-'+mode,bad);assert q.returncode!=0 and not dest.exists();r['negative'][name+'-'+mode]=q.stderr.strip()
base=r['commands']['independent-Rust']
for label in ('mate-position','overlap','abnormal-flag','orphan','sidecar','truncated'):
 cmd=base.copy();dest=out/(label+'.g.vcf');cmd[cmd.index('-O')+1]=str(dest)
 if label=='sidecar':Path(str(dest)+'.csi').write_bytes(b'preserve')
 elif label=='truncated':
  bad=out/'truncated.bam';bad.write_bytes((k/'independent.bam').read_bytes()[:50]);cmd[cmd.index('-I')+1]=str(bad)
 else:cmd[cmd.index('-I')+1]=str(k/(label+'.bam'))
 q=run(label,cmd);assert q.returncode!=0 and not dest.exists();r['negative'][label]=q.stderr.strip()
 if label=='sidecar':assert Path(str(dest)+'.csi').read_bytes()==b'preserve'
 save()
assert not [p for p in out.iterdir() if p.name.startswith('.')];r['complete']=True;save()
