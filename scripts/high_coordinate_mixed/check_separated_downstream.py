"""Fresh two-order downstream differential for the admitted separated Caller profile."""
import argparse,hashlib,json,os,subprocess,time
from pathlib import Path
import pysam
p=argparse.ArgumentParser(description=__doc__)
for k in ('case','binary','jar','output'):p.add_argument('--'+k,type=Path,required=True)
p.add_argument('--record-blocker',action='store_true')
a=p.parse_args();case=a.case.resolve();out=a.output.resolve();out.mkdir(exist_ok=False);binary=a.binary.resolve();jar=a.jar.resolve();start=time.monotonic();sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
m=json.loads((case/'results.json').read_text())
for n,h in m['input_sha256'].items():assert sha(case/n)==h
assert sha(jar)=='882e180707e0e6887885853fc486fa54098620fe9a80bdcdaaa655c7e3861365'
ref=case/'ref.fa';interval='admissionSynthetic:400-1750'
# Independent covered reference sample: original geometry, reference bases, new sample ID.
with pysam.AlignmentFile(str(case/'reads.bam')) as src,pysam.FastaFile(str(ref)) as fasta:
 h=src.header.to_dict()
 for rg in h['RG']:rg['SM']='coveredReference'
 with pysam.AlignmentFile(str(out/'reference.bam'),'wb',header=h) as dst:
  for read in src:
   quality=read.query_qualities;read.query_sequence=fasta.fetch(read.reference_name,read.reference_start,read.reference_end);read.query_qualities=quality
   for tag in ('MD','NM'):
    if read.has_tag(tag):read.set_tag(tag,None)
   dst.write(read)
pysam.index(str(out/'reference.bam'));java=['java','-Xmx512m','-jar',str(jar)];report={'binary_sha256':sha(binary),'jar_sha256':sha(jar),'commands':{},'runs':{},'comparisons':{},'input_sha256':m['input_sha256'],'reference_bam_sha256':sha(out/'reference.bam'),'complete':False}
def save():
 report['seconds']=time.monotonic()-start;(out/'results.json').write_text(json.dumps(report,indent=2)+'\n')
def run(label,cmd,rust=False):
 q=subprocess.run(cmd,capture_output=True,text=True,env=os.environ|({'PATH':''} if rust else {}));(out/(label+'.log')).write_text(q.stdout+q.stderr);report['commands'][label]=cmd;report['runs'][label]={'code':q.returncode,'error':q.stderr.strip() if q.returncode else None};save();return q
rows=lambda p:[l for l in p.read_text().splitlines() if not l.startswith('#')]
for sample,bam in [('A',case/'reads.bam'),('R',out/'reference.bam')]:
 for impl,prefix in [('Broad',java),('Rust',[str(binary)])]:
  dest=out/(sample+'.'+impl+'.g.vcf');cmd=prefix+['HaplotypeCaller','-R',str(ref),'-I',str(bam),'-L',interval,'-ERC','GVCF','--create-output-variant-index','false','-O',str(dest)]
  if impl=='Rust':cmd+=['--rust-experimental','true']+(['--rust-reference-only','true'] if sample=='R' else [])
  q=run(sample+'-'+impl+'-Caller',cmd,impl=='Rust');assert q.returncode==0,q.stderr
 x,y=rows(out/(sample+'.Rust.g.vcf')),rows(out/(sample+'.Broad.g.vcf'));assert x==y;report['comparisons'][sample+'-Caller']={'rows':len(x),'equal':True};save()
for order in [('A','R'),('R','A')]:
 tag='-'.join(order)
 for impl,prefix in [('Broad',java),('Rust',[str(binary)])]:
  dest=out/(tag+'.'+impl+'.g.vcf');cmd=prefix+['CombineGVCFs','-R',str(ref)]+sum([['-V',str(out/(s+'.'+impl+'.g.vcf'))] for s in order],[])+['-O',str(dest),'--create-output-variant-index','false']
  if impl=='Rust':cmd+=['--rust-experimental','true','--rust-input-mode','rust-pair']
  q=run(tag+'-'+impl+'-Combine',cmd,impl=='Rust')
  if q.returncode:
   assert impl=='Rust' and not dest.exists();continue
  report['comparisons'][tag+'-'+impl+'-Combine']={'rows':rows(dest)}
  final=out/(tag+'.'+impl+'.vcf');cmd=prefix+['GenotypeGVCFs','-R',str(ref),'-V',str(dest),'-O',str(final),'--create-output-variant-index','false']
  if impl=='Rust':cmd+=['--rust-experimental','true','--rust-input-mode','rust-pair']
  q=run(tag+'-'+impl+'-Genotype',cmd,impl=='Rust');assert impl=='Rust' or q.returncode==0
  if q.returncode:assert not final.exists()
  else:report['comparisons'][tag+'-'+impl+'-Genotype']={'rows':rows(final)}
 save()
report['complete']=False;save();print(json.dumps({'runs':report['runs'],'counts':{k:len(v['rows']) if isinstance(v['rows'],list) else v['rows'] for k,v in report['comparisons'].items()}}))

if not a.record_blocker:
 for tag in ('A-R','R-A'):
  x,y=rows(out/(tag+'.Rust.g.vcf')),rows(out/(tag+'.Broad.g.vcf'));assert x==y
  report['comparisons'][tag+'-full-merge']={'rows':len(x),'equal':True}
  assert report['runs'][tag+'-Rust-Genotype']['code']==2
  assert not (out/(tag+'.Rust.vcf')).exists()
  with pysam.VariantFile(str(out/(tag+'.Rust.g.vcf'))) as v:assert len(list(v))==len(x)
 report['negative']={};original=(out/'A.Rust.g.vcf').read_text()
 for label in ('missing-source','duplicate-source','shared-source','wrong-anchor','phase-field','third-event','late-END'):
  lines=original.splitlines();variants=[i for i,l in enumerate(lines) if not l.startswith('#') and l.split('\t')[4]!='<NON_REF>']
  if label=='missing-source':lines=[l for l in lines if not l.startswith('##source=')]
  elif label=='duplicate-source':lines.insert(1,'##source=gatk-rust-separated-snps-development')
  elif label=='shared-source':lines=[l.replace('gatk-rust-separated-snps-development','gatk-rust-joint-snps-diagnostic-v1') for l in lines]
  else:
   i=variants[1] if label!='late-END' else len(lines)-1;c=lines[i].split('\t')
   if label=='wrong-anchor':c[1]=str(int(c[1])+1)
   elif label=='phase-field':c[8]+=':PS';c[9]+=':'+c[1]
   elif label=='third-event':lines.insert(i,lines[variants[0]])
   elif label=='late-END':c[7]='END='+str(int(c[1])-1)
   if label!='third-event':lines[i]='\t'.join(c)
  bad=out/(label+'.input.g.vcf');bad.write_text('\n'.join(lines)+'\n');dest=out/(label+'.output.g.vcf');cmd=report['commands']['A-R-Rust-Combine'].copy();cmd[cmd.index('-V')+1]=str(bad);cmd[cmd.index('-O')+1]=str(dest)
  q=run(label,cmd,True);assert q.returncode==2 and not dest.exists(),label;report['negative'][label]=q.stderr.strip();save()
 target=out/'A-R.Rust.g.vcf';before=sha(target);q=run('existing-output',report['commands']['A-R-Rust-Combine'],True);assert q.returncode==2 and sha(target)==before
 report['no_clobber']=True;report['complete']=True;save()
