"""Fresh third synthetic Caller and installed three-sample admission differential."""
import argparse, hashlib, json, os, subprocess, time
from pathlib import Path
import pysam
p=argparse.ArgumentParser(description=__doc__)
for k in ('fixture','case','reference-bam','binary','jar','output'):p.add_argument('--'+k,type=Path,required=True)
p.add_argument('--one-uncovered',action='store_true');p.add_argument('--five-sample',action='store_true');p.add_argument('--require-match',action='store_true');a=p.parse_args();f=a.fixture.resolve();case=a.case.resolve();out=a.output.resolve();binary=a.binary.resolve();jar=a.jar.resolve();bam=a.reference_bam.resolve();sha=lambda x:hashlib.sha256(x.read_bytes()).hexdigest()
lock=json.loads((case/'results.json').read_text());assert lock['complete'] and lock['chain_complete'];assert sha(f/'ref.fa')==lock['inputs']['ref.fa'];assert sha(bam)==lock['inputs']['reference.bam'];assert sha(jar)==lock['jar_sha256'];out.mkdir(exist_ok=False);start=time.monotonic();r={'complete':False,'commands':{},'runs':{},'inputs':{'reference':sha(f/'ref.fa'),'parent_reference_bam':sha(bam),'binary':sha(binary),'jar':sha(jar)},'comparisons':{}}
def save():r['seconds']=time.monotonic()-start;(out/'results.json').write_text(json.dumps(r,indent=2)+'\n')
def run(label,cmd):
 r['commands'][label]=cmd;q=subprocess.run(cmd,text=True,capture_output=True,env=os.environ|({'PATH':''} if cmd[0]==str(binary) else {}));(out/(label+'.log')).write_text(q.stdout+q.stderr);dest=Path(cmd[cmd.index('-O')+1]);r['runs'][label]={'code':q.returncode,'error':q.stderr if q.returncode else None,'output_exists':dest.exists()};save()
 if q.returncode:assert not dest.exists()
 return q.returncode
rows=lambda x:[l for l in x.read_text().splitlines() if not l.startswith('#')]
# Independent named sample with exact-reference reads shifted upstream: not a rewritten gVCF.
new=out/'N.bam'
with pysam.AlignmentFile(str(bam),'rb') as src,pysam.FastaFile(str(f/'ref.fa')) as ref:
 h=src.header.to_dict();h['RG']=[{'ID':'N','SM':'N','PL':'ILLUMINA'}]
 with pysam.AlignmentFile(str(new),'wb',header=h) as dst:
  for i,old in enumerate(src):
   x=pysam.AlignedSegment(dst.header);x.query_name='artificial_uncovered_'+str(i);x.flag=0;x.reference_id=old.reference_id;x.reference_start=old.reference_start-200;x.mapping_quality=60;x.cigartuples=[(0,old.query_length)];x.query_sequence=ref.fetch(ref.references[x.reference_id],x.reference_start,x.reference_start+old.query_length);x.query_qualities=[40]*old.query_length;x.set_tag('RG','N');assert x.reference_end<1169;dst.write(x)
pysam.index(str(new));r['inputs']['N.bam']=sha(new);r['inputs']['N.bam.bai']=sha(Path(str(new)+'.bai'))
java=['java','-Xmx512m','-jar',str(jar)];ref=['-R',str(f/'ref.fa')]
for impl,prefix in [('Broad',java),('Rust',[str(binary)])]:
 cmd=prefix+['HaplotypeCaller']+ref+['-I',str(new),'-L','artificialHigh:900-1400','-ERC','GVCF','--create-output-variant-index','false','-O',str(out/('N.'+impl+'.g.vcf'))]
 if impl=='Rust':cmd+=['--rust-experimental','true','--rust-reference-only','true']
 run('N-'+impl,cmd)
if (out/'N.Rust.g.vcf').exists():r['comparisons']['N']={'actual':rows(out/'N.Rust.g.vcf'),'expected':rows(out/'N.Broad.g.vcf')};r['comparisons']['N']['equal']=r['comparisons']['N']['actual']==r['comparisons']['N']['expected'];save()
if a.five_sample:
 for sample,parent in [('R2',bam),('N2',bam if a.one_uncovered else new)]:
  target=out/(sample+'.bam')
  with pysam.AlignmentFile(str(parent),'rb') as src:
   header=src.header.to_dict();header['RG']=[{'ID':sample,'SM':sample,'PL':'ILLUMINA'}]
   with pysam.AlignmentFile(str(target),'wb',header=header) as dst:
    for i,x in enumerate(src):
     x.query_name='artificial_'+sample+'_'+str(i);x.set_tag('RG',sample);dst.write(x)
  pysam.index(str(target));r['inputs'][sample+'.bam']=sha(target)
  for impl,prefix in [('Broad',java),('Rust',[str(binary)])]:
   cmd=prefix+['HaplotypeCaller']+ref+['-I',str(target),'-L','artificialHigh:900-1400','-ERC','GVCF','--create-output-variant-index','false','-O',str(out/(sample+'.'+impl+'.g.vcf'))]
   if impl=='Rust':cmd+=['--rust-experimental','true','--rust-reference-only','true']
   assert run(sample+'-'+impl,cmd)==0
  r['comparisons'][sample]={'actual':rows(out/(sample+'.Rust.g.vcf')),'expected':rows(out/(sample+'.Broad.g.vcf'))};r['comparisons'][sample]['equal']=r['comparisons'][sample]['actual']==r['comparisons'][sample]['expected'];save();assert r['comparisons'][sample]['equal']
orders=[('P','R','N','R2','N2'),('N2','R2','N','P','R')] if a.five_sample else [('P','R','N'),('N','P','R')]
mode=['--rust-cohort-size','5'] if a.five_sample else ['--rust-three-sample','true']
for order in orders:
 tag='-'.join(order)
 for impl,prefix in [('Broad',java),('Rust',[str(binary)])]:
  source=lambda s:(out if s in ('N','R2','N2') else case)/(s+'.'+impl+'.g.vcf')
  if not all(source(s).exists() for s in order):continue
  for s in order:r['inputs'][s+'.'+impl+'.g.vcf']=sha(source(s))
  cmd=prefix+['CombineGVCFs']+ref+sum([['-V',str(source(s))] for s in order],[])+['-O',str(out/(tag+'.'+impl+'.g.vcf')),'--create-output-variant-index','false']
  if impl=='Rust':cmd+=['--rust-experimental','true']+mode+(['--rust-input-mode','rust-pair'] if a.require_match else [])
  run(tag+'-'+impl+'-Combine',cmd)
 # Independently test the installed original-input contract, no relabeling.
 cmd=[str(binary),'CombineGVCFs']+ref+sum([['-V',str((out if s in ('N','R2','N2') else case)/(s+'.Broad.g.vcf'))] for s in order],[])+['-O',str(out/(tag+'.Rust-original.g.vcf')),'--create-output-variant-index','false','--rust-experimental','true']+mode;run(tag+'-Rust-original-Combine',cmd)
 for impl,prefix in [('Broad',java),('Rust',[str(binary)])]:
  # Rust original-input Genotype accepts the real Broad merged file only as explicit interoperability test.
  cmd=prefix+['GenotypeGVCFs']+ref+['-V',str(out/(tag+'.Broad.g.vcf')),'-O',str(out/(tag+'.'+impl+'.vcf')),'--create-output-variant-index','false']
  if impl=='Rust':cmd+=['--rust-experimental','true']+mode
  run(tag+'-'+impl+'-Genotype',cmd)
 if (out/(tag+'.Rust.vcf')).exists():r['comparisons'][tag]={'actual':rows(out/(tag+'.Rust.vcf')),'expected':rows(out/(tag+'.Broad.vcf'))};r['comparisons'][tag]['equal']=r['comparisons'][tag]['actual']==r['comparisons'][tag]['expected']
 else:r['comparisons'][tag]={'expected':rows(out/(tag+'.Broad.vcf')),'Rust_rejected':True}
 if a.require_match:
  actual=out/(tag+'.Rust.g.vcf');expected=out/(tag+'.Broad.g.vcf');assert actual.exists();r['comparisons'][tag+'-merge']={'actual':rows(actual),'expected':rows(expected),'equal':rows(actual)==rows(expected)};save();assert rows(actual)==rows(expected)
  original=out/(tag+'.Rust-original.g.vcf');assert original.exists() and rows(original)==rows(expected)
  dest=out/(tag+'.Rust-native.vcf');cmd=[str(binary),'GenotypeGVCFs']+ref+['-V',str(actual),'-O',str(dest),'--create-output-variant-index','false','--rust-experimental','true','--rust-input-mode','rust-pair']+mode;assert run(tag+'-Rust-native-Genotype',cmd)==0
  with pysam.VariantFile(str(dest)) as native,pysam.VariantFile(str(out/(tag+'.Broad.vcf'))) as oracle:
   assert list(native.header.samples)==list(oracle.header.samples)
   assert [tuple(v.samples['N']['GT']) for v in native]==[(None,None)]
  expected=out/(tag+'.Broad.vcf');r['comparisons'][tag+'-native-final']={'actual':rows(dest),'expected':rows(expected),'equal':rows(dest)==rows(expected)};save();assert rows(dest)==rows(expected);assert r['comparisons'][tag]['equal']
 with pysam.VariantFile(str(out/(tag+'.Broad.vcf'))) as v:
  for record in v:
   n=record.samples['N'];assert all(x is None for x in n['GT']);assert record.info['AN']==((8 if a.one_uncovered else 6) if a.five_sample else 4)
 save()
if a.require_match:
 first='-'.join(orders[0])
 r['negative']={}
 original=(out/(first+'.Rust.g.vcf')).read_text();base=r['commands'][(first+'-Rust-native-Genotype')]
 for label in ('nonzero-PL','nonzero-GQ','nonzero-MIN_DP','called-zero','missing-PL','too-many-zero','positive-flat','duplicate-sample','wrong-source','late-END','existing','default','native-bundle','original-bundle','compressed-output'):
  cmd=base.copy();dest=out/(label+'.vcf');cmd[cmd.index('-O')+1]=str(dest);lines=original.splitlines()
  if label=='existing':dest.write_bytes(b'preserve')
  elif label=='default':i=cmd.index('--rust-experimental');del cmd[i:i+2]
  elif label in ('native-bundle','original-bundle'):
   i=cmd.index('--create-output-variant-index');del cmd[i:i+2];cmd+=['--rust-output-bundle','CSI']
   if label=='original-bundle':
    i=cmd.index('--rust-input-mode');del cmd[i:i+2];cmd[cmd.index('-V')+1]=str(out/(first+'.Broad.g.vcf'))
  elif label=='compressed-output':dest=Path(str(dest)+'.gz');cmd[cmd.index('-O')+1]=str(dest)
  else:
   i=next(i for i,l in enumerate(lines) if not l.startswith('#') and l.split('\t')[4]!='<NON_REF>');c=lines[i].split('\t');keys=c[8].split(':');dp=keys.index('DP');n=next(j for j in range(9,len(c)) if c[j].split(':')[dp]=='0');v=c[n].split(':')
   if label=='duplicate-sample':
    h=next(j for j,l in enumerate(lines) if l.startswith('#CHROM'));cols=lines[h].split('\t');cols[-1]=cols[-2];lines[h]='\t'.join(cols)
   elif label=='wrong-source':lines=[l if not l.startswith('##source=') else '##source=unknown' for l in lines]
   elif label=='late-END':
    cols=lines[-1].split('\t');cols[7]='END='+str(int(cols[1])-1);lines[-1]='\t'.join(cols)
   elif label=='too-many-zero':

    for j in range(9,len(c)):
     if j!=n and c[j].split(':')[keys.index('AD')]=='.':c[j]=c[n]
    lines[i]='\t'.join(c)
   else:
    key,value={'nonzero-PL':('PL','0,1,2,3,4,5'),'nonzero-GQ':('GQ','1'),'nonzero-MIN_DP':('MIN_DP','1'),'called-zero':('GT','0/0'),'missing-PL':('PL','.'),'positive-flat':('DP','1')}[label];v[keys.index(key)]=value;c[n]=':'.join(v);lines[i]='\t'.join(c)
   bad=out/(label+'.g.vcf');bad.write_text('\n'.join(lines)+'\n');cmd[cmd.index('-V')+1]=str(bad)
  # Existing target is expected to survive; other failures must publish nothing.
  if label=='existing':
   q=subprocess.run(cmd,text=True,capture_output=True,env=os.environ|{'PATH':''});assert q.returncode!=0 and dest.read_bytes()==b'preserve';r['negative'][label]=q.stderr
  else:assert run('negative-'+label,cmd)!=0;r['negative'][label]=r['runs']['negative-'+label]['error']
  save()
 for label in ('duplicate-input','bad-source','truncated-source','existing-merge'):
  cmd=r['commands'][(first+'-Rust-Combine')].copy();dest=out/(label+'.g.vcf');cmd[cmd.index('-O')+1]=str(dest);idx=[i+1 for i,x in enumerate(cmd) if x=='-V']
  if label=='duplicate-input':cmd[idx[-1]]=cmd[idx[0]]
  elif label!='existing-merge':
   src=Path(cmd[idx[-1]]).read_text();src=src.replace('##source=gatk-rust-reference-only-development','##source=unknown') if label=='bad-source' else src[:-20];bad=out/(label+'.input.g.vcf');bad.write_text(src);cmd[idx[-1]]=str(bad)
  else:dest.write_bytes(b'preserve')
  if label=='existing-merge':
   q=subprocess.run(cmd,text=True,capture_output=True,env=os.environ|{'PATH':''});assert q.returncode!=0 and dest.read_bytes()==b'preserve';r['negative'][label]=q.stderr
  else:assert run('negative-'+label,cmd)!=0;r['negative'][label]=r['runs']['negative-'+label]['error']
  save()
r['complete']=True;r['scope']='Validated bounded native and original-source merge/final, canonical zero-depth SNP only.' if a.require_match else 'Admission differential only; no Rust three-step claim.';save()
