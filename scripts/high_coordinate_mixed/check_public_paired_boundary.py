"""Synthetic proper-FR nonoverlapping paired SNP: formal CLI boundary, no flag stripping."""
import argparse, hashlib, json, os, subprocess, time
from pathlib import Path
import pysam
p=argparse.ArgumentParser(description=__doc__)
for n in ('fixture','binary','jar','output'):p.add_argument('--'+n,type=Path,required=True)
a=p.parse_args();f=a.fixture.resolve();binary=a.binary.resolve();jar=a.jar.resolve();out=a.output.resolve()
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
locks=json.loads(Path(__file__).with_name('caller-cold-sha256.json').read_text())
for n,h in locks['inputs'].items():assert sha(f/n)==h,n
assert sha(jar)=='882e180707e0e6887885853fc486fa54098620fe9a80bdcdaaa655c7e3861365'
out.mkdir(exist_ok=False);start=time.monotonic();records=[];geometry=[]
with pysam.AlignmentFile(str(f/'A.bam')) as src,pysam.FastaFile(str(f/'ref.fa')) as ref:
 header=src.header.to_dict()
 for rg in header['RG']:rg['SM']='syntheticPairedBoundary'
 h=pysam.AlignmentHeader.from_dict(header)
 for i,original in enumerate(src):
  assert original.cigartuples==[(0,original.query_length)]
  left=original.reference_start;right=left+170;length=original.query_length;span=170+length
  assert left+length<right and right+length<=1400
  for end,pos,flag in [(1,left,99),(2,right,147)]:
   r=pysam.AlignedSegment(h);r.query_name=f'artificial_fragment_{i:03d}';r.flag=flag;r.reference_id=0;r.reference_start=pos;r.mapping_quality=original.mapping_quality;r.cigartuples=[(0,length)];r.next_reference_id=0;r.next_reference_start=right if end==1 else left;r.template_length=span if end==1 else -span
   # SAM stores reverse reads in aligned orientation. Mate sequence comes from
   # the same artificial reference, without editing any gVCF or oracle output.
   r.query_sequence=original.query_sequence if end==1 else ref.fetch(ref.references[0],pos,pos+length);r.query_qualities=original.query_qualities;r.set_tag('RG',original.get_tag('RG'));records.append(r)
  geometry.append({'name':f'artificial_fragment_{i:03d}','first_start':left+1,'first_end':left+length,'second_start':right+1,'second_end':right+length,'TLEN':span})
 records.sort(key=lambda r:(r.reference_start,r.query_name,r.flag))
 bam=out/'paired.bam'
 with pysam.AlignmentFile(str(bam),'wb',header=h) as dst:
  for r in records:dst.write(r)
pysam.index(str(bam))
with pysam.AlignmentFile(str(bam)) as b:
 reread=list(b);assert len(reread)==60
 for name in {r.query_name for r in reread}:
  pair=[r for r in reread if r.query_name==name];assert len(pair)==2
  l,z=sorted(pair,key=lambda r:r.reference_start);assert l.flag==99 and z.flag==147 and l.reference_end<z.reference_start;assert l.next_reference_start==z.reference_start and z.next_reference_start==l.reference_start
r={'complete':False,'binary_sha256':sha(binary),'jar_sha256':sha(jar),'inputs':{'original_A.bam':sha(f/'A.bam'),'ref.fa':sha(f/'ref.fa'),'paired.bam':sha(bam),'paired.bam.bai':sha(Path(str(bam)+'.bai'))},'geometry':geometry,'commands':{},'runs':{}}
def save():r['seconds']=time.monotonic()-start;(out/'results.json').write_text(json.dumps(r,indent=2)+'\n')
common=['HaplotypeCaller','-R',str(f/'ref.fa'),'-I',str(bam),'-L','artificialHigh:900-1400','-ERC','GVCF','--create-output-variant-index','false']
for name,prefix,extra in [('Broad',['java','-Xmx512m','-jar',str(jar)],[]),('Rust',[str(binary)],['--rust-experimental','true'])]:
 dest=out/(name+'.g.vcf');cmd=prefix+common+extra+['-O',str(dest)];q=subprocess.run(cmd,text=True,capture_output=True,env=os.environ|({'PATH':''} if name=='Rust' else {}));(out/(name+'.log')).write_text(q.stdout+q.stderr);r['commands'][name]=cmd;r['runs'][name]={'code':q.returncode,'error':q.stderr if q.returncode else None,'output_exists':dest.exists()};save()
 if name=='Broad':
  assert q.returncode==0,q.stderr
  data=[l for l in dest.read_text().splitlines() if not l.startswith('#')];variants=[l for l in data if l.split('\t')[4]!='<NON_REF>'];assert len(variants)==1
  c=variants[0].split('\t');r['Broad']={'rows':len(data),'all_rows':data,'variant':dict(zip(['CHROM','POS','ID','REF','ALT','QUAL','FILTER','INFO','FORMAT','sample'],c)),'sample_fields':dict(zip(c[8].split(':'),c[9].split(':')))}
  with pysam.VariantFile(str(dest)) as v:assert len(list(v))==len(data)
 else:
  assert q.returncode==2 and not dest.exists();assert 'unpaired' in q.stderr
  r['first_blocker']='Formal Rust Caller rejects paired primary evidence before fragment correction, genotype likelihoods or emission; no Rust DP/AD/PL comparison is possible.'
r['complete']=True;save()
