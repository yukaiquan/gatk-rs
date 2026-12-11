"""New artificial nonrepeat one-base deletion: actual BAM and pinned Broad oracle."""
import argparse,hashlib,json,subprocess
from pathlib import Path
import pysam
p=argparse.ArgumentParser(description=__doc__)
for k in ('fixture','jar','output'):p.add_argument('--'+k,type=Path,required=True)
a=p.parse_args();w=a.fixture.resolve();o=a.output.resolve();o.mkdir(exist_ok=False)
for n,h in json.loads(Path(__file__).with_name('hexaploid-caller-sha256.json').read_text())['inputs'].items():assert hashlib.sha256((w/n).read_bytes()).hexdigest()==h
jar=a.jar.resolve();assert hashlib.sha256(jar.read_bytes()).hexdigest()=='882e180707e0e6887885853fc486fa54098620fe9a80bdcdaaa655c7e3861365'
with pysam.FastaFile(str(w/'ref.fa')) as f:ref=f.fetch('artificialHigh')
deleted=1170;assert ref[deleted-2]!=ref[deleted-1] and ref[deleted-1]!=ref[deleted]
with pysam.AlignmentFile(str(w/'A.bam'),'rb') as src:
 h=src.header.to_dict();h['RG']=[dict(r,ID='DEL',SM='DEL') for r in h['RG']]
 with pysam.AlignmentFile(str(o/'DEL.bam'),'wb',header=h) as out:
  for i,r in enumerate(src):
   start=r.reference_start;seq=ref[start:start+110];q=list(r.query_qualities);assert len(seq)==110
   if i<15:
    k=deleted-1-start;assert 10<k<100;seq=seq[:k]+seq[k+1:];q=q[:k]+q[k+1:];r.cigartuples=[(0,k),(2,1),(0,109-k)]
   r.query_sequence=seq;r.query_qualities=q;r.set_tag('RG','DEL')
   for tag in ('NM','MD'):
    if r.has_tag(tag):r.set_tag(tag,None)
   out.write(r)
pysam.index(str(o/'DEL.bam'))
cmd=['java','-Xmx512m','-jar',str(jar),'HaplotypeCaller','-R',str(w/'ref.fa'),'-I',str(o/'DEL.bam'),'-L','artificialHigh:900-1400','--sample-ploidy','2','-ERC','GVCF','-O',str(o/'broad.g.vcf'),'-OVI','false']
(o/'command.json').write_text(json.dumps(cmd,indent=2))
with (o/'broad.log').open('w') as log:subprocess.run(cmd,stdout=log,stderr=log,check=True)
(o/'sha256.json').write_text(json.dumps({n:hashlib.sha256((o/n).read_bytes()).hexdigest() for n in ['DEL.bam','DEL.bam.bai','broad.g.vcf']},indent=2)+'\n')
