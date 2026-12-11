"""Reopen actual paired Combine products and compare installed independent Genotype."""
import argparse,hashlib,json,os,subprocess,time
from pathlib import Path
import pysam
p=argparse.ArgumentParser(description=__doc__)
for n in ('fixture','case','binary','jar','output'):p.add_argument('--'+n,type=Path,required=True)
p.add_argument('--expect-blocker',action='store_true');a=p.parse_args();f=a.fixture.resolve();case=a.case.resolve();binary=a.binary.resolve();jar=a.jar.resolve();out=a.output.resolve();sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest();lock=json.loads((case/'results.json').read_text());assert lock['complete'];assert sha(f/'ref.fa')==lock['inputs']['ref.fa'];assert sha(jar)==lock['jar_sha256'];out.mkdir(exist_ok=False);start=time.monotonic();r={'complete':False,'commands':{},'runs':{},'comparisons':{},'negative':{},'inputs':{},'binary_sha256':sha(binary)}
rows=lambda p:[l for l in p.read_text().splitlines() if not l.startswith('#')]
def save():r['seconds']=time.monotonic()-start;(out/'results.json').write_text(json.dumps(r,indent=2)+'\n')
def run(n,cmd):
 q=subprocess.run(cmd,text=True,capture_output=True,env=os.environ|({'PATH':''} if cmd[0]==str(binary) else {}));r['commands'][n]=cmd;r['runs'][n]={'code':q.returncode,'error':q.stderr if q.returncode else None};(out/(n+'.log')).write_text(q.stdout+q.stderr);save();return q
for tag in ('P-R','R-P'):
 for impl,prefix in [('Broad',['java','-Xmx512m','-jar',str(jar)]),('Rust',[str(binary)])]:
  src=case/(tag+'.'+impl+'.g.vcf');assert rows(src)==lock['comparisons'][tag]['actual' if impl=='Rust' else 'expected'];r['inputs'][tag+'-'+impl]=sha(src);dest=out/(tag+'.'+impl+'.vcf');cmd=prefix+['GenotypeGVCFs','-R',str(f/'ref.fa'),'-V',str(src),'-O',str(dest),'--create-output-variant-index','false']
  if impl=='Rust':cmd+=['--rust-experimental','true','--rust-input-mode','rust-pair']
  q=run(tag+'-'+impl,cmd)
  if impl=='Rust' and a.expect_blocker:assert q.returncode!=0 and not dest.exists()
  else:assert q.returncode==0,q.stderr
 if not a.expect_blocker:
  x=rows(out/(tag+'.Rust.vcf'));y=rows(out/(tag+'.Broad.vcf'));r['comparisons'][tag]={'actual':x,'expected':y,'equal':x==y};save();assert x==y and len(x)==1
  with pysam.VariantFile(str(out/(tag+'.Rust.vcf'))) as v,pysam.VariantFile(str(out/(tag+'.Broad.vcf'))) as b:assert list(v.header.samples)==list(b.header.samples);assert len(list(v))==1
if a.expect_blocker:r['blocker_recorded']=True;save();raise SystemExit(0)
original=(case/'P-R.Rust.g.vcf').read_text();base=r['commands']['P-R-Rust']
for label in ('missing-source','duplicate-source','bad-PL','duplicate-sample','wrong-REF','late-END','truncated','existing','wrong-reference','default','bundle'):
 cmd=base.copy();dest=out/(label+'.vcf');cmd[cmd.index('-O')+1]=str(dest)
 if label=='existing':dest.write_bytes(b'preserve')
 elif label=='default':i=cmd.index('--rust-experimental');del cmd[i:i+2]
 elif label=='bundle':i=cmd.index('--create-output-variant-index');del cmd[i:i+2];cmd+=['--rust-output-bundle','CSI']
 elif label=='wrong-reference':
  seq=''.join((f/'ref.fa').read_text().splitlines()[1:]);pos=next(int(l.split('\t')[1]) for l in original.splitlines() if not l.startswith('#') and l.split('\t')[4]!='<NON_REF>')-1;bad=out/'wrong.fa';bad.write_text('>artificialHigh\n'+seq[:pos]+next(b for b in 'ACGT' if b!=seq[pos])+seq[pos+1:]+'\n');cmd[cmd.index('-R')+1]=str(bad)
 else:
  lines=original.splitlines();i=next(i for i,l in enumerate(lines) if not l.startswith('#') and l.split('\t')[4]!='<NON_REF>')
  if label=='missing-source':lines=[l for l in lines if not l.startswith('##source=')]
  elif label=='duplicate-source':lines.insert(1,'##source=unknown')
  elif label=='duplicate-sample':
   j=next(j for j,l in enumerate(lines) if l.startswith('#CHROM'));c=lines[j].split('\t');c[-1]=c[-2];lines[j]='\t'.join(c)
  elif label=='truncated':lines[-1]=lines[-1][:20]
  else:
   if label=='late-END':i=len(lines)-1
   c=lines[i].split('\t')
   if label=='bad-PL':v=c[9].split(':');j=c[8].split(':').index('PL');v[j]=','.join(v[j].split(',')[:-1]);c[9]=':'.join(v)
   elif label=='wrong-REF':c[3]=next(b for b in 'ACGT' if b!=c[3])
   else:c[7]='END='+str(int(c[1])-1)
   lines[i]='\t'.join(c)
  bad=out/(label+'.g.vcf');bad.write_text('\n'.join(lines)+'\n');cmd[cmd.index('-V')+1]=str(bad)
 q=run(label,cmd);assert q.returncode!=0
 if label=='existing':assert dest.read_bytes()==b'preserve'
 else:assert not dest.exists()
 r['negative'][label]=q.stderr.strip();save()
r['complete']=True;save()
