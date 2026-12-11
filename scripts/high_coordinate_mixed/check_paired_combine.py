"""Fresh paired Caller + covered reference to plain Combine, optionally followed by independent Genotype."""
import argparse,hashlib,json,os,subprocess,time,sys
from pathlib import Path
import pysam
p=argparse.ArgumentParser(description=__doc__)
for n in ('fixture','paired-case','reference-case','binary','jar','output'):p.add_argument('--'+n,type=Path,required=True)
p.add_argument('--with-genotype',action='store_true',help='Run independent Genotype on newly generated same-implementation merges');p.add_argument('--expect-blocker',action='store_true');a=p.parse_args();f=a.fixture.resolve();pc=a.paired_case.resolve();rc=a.reference_case.resolve();binary=a.binary.resolve();jar=a.jar.resolve();out=a.output.resolve();sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest();lock=json.loads((pc/'results.json').read_text());assert sha(pc/'paired.bam')==lock['inputs']['paired.bam'];assert sha(f/'ref.fa')==lock['inputs']['ref.fa'];assert sha(rc/'FWD.bam')=='6733d7aee95cd7c022b9152bcca1ed955986228c1cd2453cbc5b814bbe009238';assert sha(jar)==lock['jar_sha256'];out.mkdir(exist_ok=False);start=time.monotonic();r={'complete':False,'commands':{},'runs':{},'comparisons':{},'negative':{},'inputs':{'paired.bam':sha(pc/'paired.bam'),'reference.bam':sha(rc/'FWD.bam'),'ref.fa':sha(f/'ref.fa')},'binary_sha256':sha(binary),'jar_sha256':sha(jar)}
def save():r['seconds']=time.monotonic()-start;(out/'results.json').write_text(json.dumps(r,indent=2)+'\n')
def run(n,cmd):
 q=subprocess.run(cmd,text=True,capture_output=True,env=os.environ|({'PATH':''} if cmd[0]==str(binary) else {}));r['commands'][n]=cmd;r['runs'][n]={'code':q.returncode,'error':q.stderr if q.returncode else None};(out/(n+'.log')).write_text(q.stdout+q.stderr);save();return q
rows=lambda p:[l for l in p.read_text().splitlines() if not l.startswith('#')]
java=['java','-Xmx512m','-jar',str(jar)];ref=['-R',str(f/'ref.fa')]
for s,bam in [('P',pc/'paired.bam'),('R',rc/'FWD.bam')]:
 for impl,prefix in [('Broad',java),('Rust',[str(binary)])]:
  cmd=prefix+['HaplotypeCaller']+ref+['-I',str(bam),'-L','artificialHigh:900-1400','-ERC','GVCF','--create-output-variant-index','false','-O',str(out/(s+'.'+impl+'.g.vcf'))]
  if impl=='Rust':cmd+=['--rust-experimental','true']+(['--rust-reference-only','true'] if s=='R' else [])
  assert run(s+'-'+impl,cmd).returncode==0
 actual=rows(out/(s+'.Rust.g.vcf'));expected=rows(out/(s+'.Broad.g.vcf'));r['comparisons'][s]={'rows':len(actual),'equal':actual==expected,'actual':actual,'expected':expected};save();assert actual==expected
for order in [('P','R'),('R','P')]:
 tag='-'.join(order)
 for impl,prefix in [('Broad',java),('Rust',[str(binary)])]:
  dest=out/(tag+'.'+impl+'.g.vcf');cmd=prefix+['CombineGVCFs']+ref+sum([['-V',str(out/(s+'.'+impl+'.g.vcf'))] for s in order],[])+['-O',str(dest),'--create-output-variant-index','false']
  if impl=='Rust':cmd+=['--rust-experimental','true','--rust-input-mode','rust-pair']
  q=run(tag+'-'+impl,cmd)
  if a.expect_blocker and impl=='Rust':assert q.returncode!=0 and not dest.exists()
  else:assert q.returncode==0,q.stderr
 if not a.expect_blocker:
  actual=rows(out/(tag+'.Rust.g.vcf'));expected=rows(out/(tag+'.Broad.g.vcf'));r['comparisons'][tag]={'rows':len(actual),'equal':actual==expected,'actual':actual,'expected':expected};save();assert actual==expected
  with pysam.VariantFile(str(out/(tag+'.Rust.g.vcf'))) as v:assert len(list(v))==len(actual)
if a.expect_blocker:r['blocker_recorded']=True;save();raise SystemExit(0)
base=r['commands']['P-R-Rust'];original=(out/'P.Rust.g.vcf').read_text()
for label in ('missing-source','duplicate-source','bad-declaration','bad-PL','late-END','truncated','wrong-REF','duplicate-sample','existing'):
 cmd=base.copy();dest=out/(label+'.result.g.vcf');cmd[cmd.index('-O')+1]=str(dest)
 if label=='existing':dest.write_bytes(b'preserve')
 elif label=='duplicate-sample':
  i=[i for i,x in enumerate(cmd) if x=='-V'];cmd[i[1]+1]=cmd[i[0]+1]
 else:
  lines=original.splitlines();i=next(i for i,l in enumerate(lines) if not l.startswith('#') and l.split('\t')[4]!='<NON_REF>')
  if label=='missing-source':lines=[l for l in lines if not l.startswith('##source=')]
  elif label=='duplicate-source':lines.insert(1,'##source=unknown')
  elif label=='bad-declaration':lines=[l.replace('ID=PL,Number=G','ID=PL,Number=R') for l in lines]
  elif label=='truncated':lines[-1]=lines[-1][:20]
  else:
   if label=='late-END':i=len(lines)-1
   c=lines[i].split('\t')
   if label=='bad-PL':v=c[9].split(':');j=c[8].split(':').index('PL');v[j]=','.join(v[j].split(',')[:-1]);c[9]=':'.join(v)
   elif label=='wrong-REF':c[3]=next(b for b in 'ACGT' if b!=c[3])
   else:c[7]='END='+str(int(c[1])-1)
   lines[i]='\t'.join(c)
  bad=out/(label+'.input.g.vcf');bad.write_text('\n'.join(lines)+'\n');cmd[cmd.index('-V')+1]=str(bad)
 q=run(label,cmd);assert q.returncode!=0
 if label=='existing':assert dest.read_bytes()==b'preserve'
 else:assert not dest.exists()
 r['negative'][label]=q.stderr.strip();save()
# Historical Combine-only acceptance retains its closed-Genotype assertion.
if not a.with_genotype:
 dest=out/'unsupported-final.vcf';cmd=[str(binary),'GenotypeGVCFs']+ref+['-V',str(out/'P-R.Rust.g.vcf'),'--rust-experimental','true','--rust-input-mode','rust-pair','--create-output-variant-index','false','-O',str(dest)];q=run('Genotype-still-closed',cmd);assert q.returncode!=0 and not dest.exists();r['negative']['Genotype-still-closed']=q.stderr.strip()
cmd=base.copy();i=cmd.index('--create-output-variant-index');del cmd[i:i+2];dest=out/'unsupported-bundle';cmd[cmd.index('-O')+1]=str(dest);cmd+=['--rust-output-bundle','CSI'];q=run('bundle-still-closed',cmd);assert q.returncode!=0 and not dest.exists();r['negative']['bundle-still-closed']=q.stderr.strip()
r['complete']=True;save()

if a.with_genotype:
 r['chain_complete']=False;save()
 cmd=[sys.executable,str(Path(__file__).with_name('check_paired_genotype.py')),'--fixture',str(f),'--case',str(out),'--binary',str(binary),'--jar',str(jar),'--output',str(out/'genotype')]
 q=run('fresh-Genotype',cmd)
 if q.returncode!=0:r['complete']=False;save()
 assert q.returncode==0,q.stderr
 r['genotype']=json.loads((out/'genotype'/'results.json').read_text());assert r['genotype']['complete'];r['chain_complete']=True;r['complete']=True;save()
