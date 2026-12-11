"""Independent artificial high-coordinate reference contributor and actual Broad oracle."""
import argparse,hashlib,json,subprocess
from pathlib import Path
import pysam
p=argparse.ArgumentParser();p.add_argument('--baseline',type=Path,required=True);p.add_argument('--jar',type=Path,required=True);p.add_argument('--output',type=Path,required=True);a=p.parse_args();b=a.baseline.resolve();o=a.output.resolve();o.mkdir(exist_ok=False)
sha=lambda p:hashlib.file_digest(p.open('rb'),'sha256').hexdigest()
for n,h in json.loads((b/'input-sha256.json').read_text()).items():assert sha(b/n)==h,n
assert sha(a.jar)=='882e180707e0e6887885853fc486fa54098620fe9a80bdcdaaa655c7e3861365'
with pysam.FastaFile(str(b/'ref.fa')) as ref,pysam.AlignmentFile(str(b/'A.bam'),'rb') as src:
 h=src.header.to_dict()
 for g in h['RG']:g['SM']='R'
 with pysam.AlignmentFile(str(o/'R.bam'),'wb',header=h) as dst:
  for r in src:
   q=r.query_qualities;r.query_sequence=ref.fetch('artificialHigh',r.reference_start,r.reference_end);r.query_qualities=q
   for tag in ('MD','NM'):
    if r.has_tag(tag):r.set_tag(tag,None)
   dst.write(r)
pysam.index('-c',str(o/'R.bam'));cmds=[]
def run(args,label):
 cmd=['java','-Xmx512m','-jar',str(a.jar.resolve())]+args;cmds.append(cmd)
 with (o/(label+'.log')).open('w') as f:r=subprocess.run(cmd,stdout=f,stderr=subprocess.STDOUT)
 assert r.returncode==0,label
for n,bam in [('A',b/'A.bam'),('R',o/'R.bam')]:run(['HaplotypeCaller','-R',str(b/'ref.fa'),'-I',str(bam),'-L','artificialHigh:536871812-536872312','-ERC','GVCF','-OVI','false','-O',str(o/(n+'.g.vcf'))],n)
for order in ['AR','RA']:
 args=['CombineGVCFs','-R',str(b/'ref.fa')]
 for n in order:args+=['-V',str(o/(n+'.g.vcf'))]
 run(args+['-OVI','false','-O',str(o/(order+'.g.vcf'))],order)
(o/'sha256.json').write_text(json.dumps({n:sha(o/n) for n in ['R.bam','R.bam.csi','A.g.vcf','R.g.vcf','AR.g.vcf','RA.g.vcf']},indent=2)+'\n');(o/'commands.json').write_text(json.dumps(cmds,indent=2)+'\n')
print({n:sum(not l.startswith('#') for l in (o/(n+'.g.vcf')).read_text().splitlines()) for n in ['A','R','AR','RA']})
