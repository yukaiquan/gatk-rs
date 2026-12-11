"""New artificial same-ALT SNP cohort; reads only the locked nonorganism reference."""
import argparse,hashlib,json,subprocess,shutil
from pathlib import Path
import pysam
p=argparse.ArgumentParser(description=__doc__)
p.add_argument('--reference',type=Path,required=True);p.add_argument('--jar',type=Path,required=True);p.add_argument('--output',type=Path,required=True)
a=p.parse_args();assert hashlib.sha256(a.reference.read_bytes()).hexdigest()=='865c71da18e6dac074436fb1119d44edae110775297474ffe62c0b4d5f9d5503'
assert hashlib.sha256(a.jar.read_bytes()).hexdigest()=='882e180707e0e6887885853fc486fa54098620fe9a80bdcdaaa655c7e3861365'
o=a.output.resolve();o.mkdir(exist_ok=False);ref=o/'ref.fa';shutil.copyfile(a.reference,ref);pysam.faidx(str(ref));(o/'ref.dict').write_text('@HD\tVN:1.6\tSO:unsorted\n@SQ\tSN:artificialHigh\tLN:2000\n')
seq=''.join(ref.read_text().splitlines()[1:]);pos=1169;alt=next(x for x in 'ACGT' if x!=seq[pos-1]);commands=[]
def broad(label,args):
 cmd=['java','-Xmx512m','-jar',str(a.jar.resolve()),*map(str,args)];commands.append(cmd)
 with (o/(label+'.log')).open('w') as log:subprocess.run(cmd,stdout=log,stderr=subprocess.STDOUT,check=True)
for name,ploidy,depth,mq in [('A',2,30,60),('B',4,24,50),('C',6,18,60)]:
 bam=o/(name+'.bam');header={'HD':{'VN':'1.6','SO':'coordinate'},'SQ':[{'SN':'artificialHigh','LN':2000}],'RG':[{'ID':name,'SM':name,'PL':'ILLUMINA','LB':'artificial','PU':name}]}
 with pysam.AlignmentFile(str(bam),'wb',header=header) as f:
  for i in range(depth):
   lo=1100+i//3+(5 if name=='B' else 0);s=seq[lo:lo+110]
   if name!='C' and i%2==0:k=pos-1-lo;s=s[:k]+alt+s[k+1:]
   r=pysam.AlignedSegment(f.header);r.query_name=f'numeric-artificial-{name}-{i}';r.flag=16 if i%4>=2 else 0;r.reference_id=0;r.reference_start=lo;r.mapping_quality=mq;r.query_sequence=s;r.query_qualities=[39]*110;r.cigartuples=[(0,110)];r.set_tag('RG',name);f.write(r)
 pysam.index(str(bam))
 broad(name,['HaplotypeCaller','-R',ref,'-I',bam,'-L','artificialHigh:1145-1190','--sample-ploidy',ploidy,'-ERC','GVCF','-O',o/(name+'.g.vcf'),'-OVI','false'])
for order in ['ABC','CBA']:
 merged=o/(order+'.g.vcf');broad(order+'-merge',['CombineGVCFs','-R',ref,*[v for s in order for v in ['-V',o/(s+'.g.vcf')]],'-O',merged,'-OVI','false'])
 broad(order+'-final',['GenotypeGVCFs','-R',ref,'-V',merged,'-O',o/(order+'.vcf'),'-OVI','false'])
(o/'commands.json').write_text(json.dumps(commands,indent=2)+'\n');(o/'hashes.json').write_text(json.dumps({p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in o.iterdir() if p.suffix in ['.vcf','.bam','.fa']},indent=2)+'\n')
print('Broad same-ALT baseline complete')
