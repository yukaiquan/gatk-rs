"""Installed Combine-only differential, actual independent Caller products."""
import argparse,hashlib,json,os,subprocess,time
from pathlib import Path
import pysam
p=argparse.ArgumentParser(description=__doc__)
for k in ('case','geometry','binary','jar','output'):p.add_argument('--'+k,type=Path,required=True)
p.add_argument('--require-match',action='store_true');a=p.parse_args();case=a.case.resolve();geom=a.geometry.resolve();binary=a.binary.resolve();jar=a.jar.resolve();out=a.output.resolve();out.mkdir(exist_ok=False);start=time.monotonic()
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest();lock=json.loads((case/'results.json').read_text());assert lock['complete']
assert sha(jar)==lock['inputs']['jar'];assert sha(geom/'ref.fa')==lock['inputs']['reference']
rows=lambda p:[l for l in p.read_text().splitlines() if not l.startswith('#')]
for sample in ('A','B','C'):
 for impl in ('Rust','Broad'):assert rows(case/(sample+'.'+impl+'.g.vcf'))==lock['comparisons'][sample][impl]
r={'complete':False,'inputs':{s+'.'+i:sha(case/(s+'.'+i+'.g.vcf')) for s in ('A','B','C') for i in ('Rust','Broad')},'binary':sha(binary),'commands':{},'runs':{},'comparisons':{}}
def save():r['seconds']=time.monotonic()-start;(out/'results.json').write_text(json.dumps(r,indent=2)+'\n')
def run(label,cmd):
 q=subprocess.run(cmd,text=True,capture_output=True,env=os.environ|({'PATH':''} if cmd[0]==str(binary) else {}));r['commands'][label]=cmd;r['runs'][label]={'code':q.returncode,'error':q.stderr.strip() if q.returncode else None};(out/(label+'.log')).write_text(q.stdout+q.stderr);save();return q
for order in [('A','B','C'),('C','B','A')]:
 tag='-'.join(order)
 for impl,prefix in [('Broad',['java','-Xmx512m','-jar',str(jar)]),('Rust',[str(binary)])]:
  dest=out/(tag+'.'+impl+'.g.vcf');cmd=prefix+['CombineGVCFs','-R',str(geom/'ref.fa')]+sum([['-V',str(case/(s+'.'+impl+'.g.vcf'))] for s in order],[])+['-O',str(dest),'--create-output-variant-index','false']
  if impl=='Rust':cmd+=['--rust-experimental','true','--rust-three-sample','true','--rust-input-mode','rust-pair']
  q=run(tag+'-'+impl,cmd)
  if q.returncode:assert impl=='Rust' and not dest.exists()
  else:
   with pysam.VariantFile(str(dest)) as v:assert len(list(v))==len(rows(dest))
 x,y=out/(tag+'.Rust.g.vcf'),out/(tag+'.Broad.g.vcf');r['comparisons'][tag]={'expected':rows(y),'actual':rows(x) if x.exists() else None,'equal':x.exists() and rows(x)==rows(y)};save()
 if a.require_match:
  assert r['comparisons'][tag]['equal']
  with pysam.VariantFile(str(x)) as xv,pysam.VariantFile(str(y)) as yv:
   assert list(xv.header.samples)==list(yv.header.samples)
   r['comparisons'][tag]['samples']=list(xv.header.samples)
  save()
if a.require_match:
 r['negative']={};original=(case/'A.Rust.g.vcf').read_text()
 for label in ('missing-source','wrong-source','duplicate-source','late-END','wrong-REF','truncated-PL','duplicate-sample','phase-field'):
  lines=original.splitlines();idx=next(i for i,l in enumerate(lines) if not l.startswith('#') and l.split('\t')[4]!='<NON_REF>')
  if label=='missing-source':lines=[l for l in lines if not l.startswith('##source=')]
  elif label=='wrong-source':lines=[l.replace('gatk-rust-snp-remote-reference-development-v1','gatk-rust-separated-snps-development') for l in lines]
  elif label=='duplicate-source':lines.insert(1,'##source=gatk-rust-snp-remote-reference-development-v1')
  elif label=='duplicate-sample':lines=[l.rsplit('\t',1)[0]+'\tB' if l.startswith('#CHROM') else l for l in lines]
  else:
   i=len(lines)-1 if label=='late-END' else idx;c=lines[i].split('\t')
   if label=='late-END':c[7]='END='+str(int(c[1])-1)
   elif label=='wrong-REF':c[3]=next(b for b in 'ACGT' if b!=c[3])
   elif label=='truncated-PL':
    keys=c[8].split(':');v=c[9].split(':');j=keys.index('PL');v[j]=','.join(v[j].split(',')[:-1]);c[9]=':'.join(v)
   elif label=='phase-field':c[8]+=':PS';c[9]+=':'+c[1]
   lines[i]='\t'.join(c)
  bad=out/(label+'.input.g.vcf');bad.write_text('\n'.join(lines)+'\n');cmd=r['commands']['A-B-C-Rust'].copy();cmd[cmd.index('-V')+1]=str(bad);dest=out/(label+'.g.vcf');cmd[cmd.index('-O')+1]=str(dest);q=run(label,cmd);assert q.returncode!=0 and not dest.exists();r['negative'][label]=q.stderr.strip()
 for label,flag in [('missing-mode','--rust-three-sample'),('missing-experimental','--rust-experimental')]:
  cmd=r['commands']['A-B-C-Rust'].copy();i=cmd.index(flag);del cmd[i:i+2];dest=out/(label+'.g.vcf');cmd[cmd.index('-O')+1]=str(dest);q=run(label,cmd);assert q.returncode!=0 and not dest.exists();r['negative'][label]=q.stderr.strip()
 # Wrong coverage role: reference-only sample is uncovered at both sites.
 lines=(case/'C.Rust.g.vcf').read_text().splitlines()
 for i,line in enumerate(lines):
  if line.startswith('#'):continue
  fields=line.split('\t');assert fields[4]=='<NON_REF>';fields[9]='0/0:0:0:0:0,0,0';lines[i]='\t'.join(fields)
 bad=out/'zero-both.input.g.vcf';bad.write_text('\n'.join(lines)+'\n');cmd=r['commands']['A-B-C-Rust'].copy();indices=[i for i,x in enumerate(cmd) if x=='-V'];cmd[indices[2]+1]=str(bad);dest=out/'zero-both.g.vcf';cmd[cmd.index('-O')+1]=str(dest);q=run('zero-both',cmd);assert q.returncode!=0 and not dest.exists();r['negative']['zero-both']=q.stderr.strip()
 cmd=r['commands']['A-B-C-Rust'];target=Path(cmd[cmd.index('-O')+1]);before=sha(target);q=run('existing-output',cmd);assert q.returncode!=0 and sha(target)==before;r['negative']['existing-output']=q.stderr.strip()
 # New merged provenance must remain rejected by unchanged Genotype.
 dest=out/'unsupported-final.vcf';q=run('Genotype-still-rejected',[str(binary),'GenotypeGVCFs','-R',str(geom/'ref.fa'),'-V',str(target),'-O',str(dest),'--create-output-variant-index','false','--rust-experimental','true','--rust-three-sample','true','--rust-input-mode','rust-pair']);assert q.returncode!=0 and not dest.exists();r['negative']['Genotype-still-rejected']=q.stderr.strip()
r['complete']=True;save();print(json.dumps({'runs':r['runs'],'equal':{k:v['equal'] for k,v in r['comparisons'].items()}}))
