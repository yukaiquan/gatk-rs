"""Independent artificial single-SNP dose oracle, never a Rust output generator."""
import argparse,hashlib,json,subprocess
from pathlib import Path
import pysam
p=argparse.ArgumentParser(description=__doc__)
for k in ('fixture','jar','output'):p.add_argument('--'+k,type=Path,required=True)
g=p.add_mutually_exclusive_group()
g.add_argument('--diploid-reference',action='store_true')
g.add_argument('--diploid-uncovered',action='store_true')
a=p.parse_args();w=a.fixture.resolve();o=a.output.resolve();o.mkdir(exist_ok=False);jar=a.jar.resolve()
assert hashlib.sha256(jar.read_bytes()).hexdigest()=='882e180707e0e6887885853fc486fa54098620fe9a80bdcdaaa655c7e3861365'
for n,h in json.loads(Path(__file__).with_name('hexaploid-caller-sha256.json').read_text())['inputs'].items():assert hashlib.sha256((w/n).read_bytes()).hexdigest()==h,n
commands=[]
def run(cmd,label):
 commands.append(cmd);(o/'commands.json').write_text(json.dumps(commands,indent=2)+'\n')
 with (o/(label+'.log')).open('w') as f:subprocess.run(cmd,stdout=f,stderr=f,check=True)
for pl,name,alt_count in [(2,'D2',0 if (a.diploid_reference or a.diploid_uncovered) else 15),(4,'T4',8),(6,'H6',10)]:
 with pysam.AlignmentFile(str(w/'A.bam'),'rb') as src:
  header=src.header.to_dict();header['RG']=[dict(r,ID=name,SM=name) for r in header['RG']]
  with pysam.AlignmentFile(str(o/(name+'.bam')),'wb',header=header) as out:
   for i,r in enumerate(src):
    q=r.query_qualities;seq=list(r.query_sequence);offset=1169-1-r.reference_start;assert r.cigarstring=='110M' and 0<=offset<len(seq)
    seq[offset]='A' if i<alt_count else 'T'
    if pl==2 and a.diploid_uncovered:
     seq=seq[:50];q=q[:50];r.cigartuples=[(0,50)];assert r.reference_start+50<1169
    r.query_sequence=''.join(seq);r.query_qualities=q;r.set_tag('RG',name)
    for tag in ('NM','MD'):
     if r.has_tag(tag):r.set_tag(tag,None)
    out.write(r)
 pysam.index(str(o/(name+'.bam')))
 run(['java','-Xmx512m','-jar',str(jar),'HaplotypeCaller','-R',str(w/'ref.fa'),'-I',str(o/(name+'.bam')),'-L','artificialHigh:900-1400','--sample-ploidy',str(pl),'-ERC','GVCF','-O',str(o/(name+'.broad.g.vcf')),'-OVI','false'],name+'-caller')
 print(name,'Broad complete',flush=True)
for label,order in [('DTH',['D2','T4','H6']),('HTD',['H6','T4','D2'])]:
 cmd=['java','-Xmx512m','-jar',str(jar),'CombineGVCFs','-R',str(w/'ref.fa')]
 for name in order:cmd+=['-V',str(o/(name+'.broad.g.vcf'))]
 run(cmd+['-O',str(o/(label+'.broad.merged.g.vcf')),'-OVI','false'],label+'-combine')
 run(['java','-Xmx512m','-jar',str(jar),'GenotypeGVCFs','-R',str(w/'ref.fa'),'-V',str(o/(label+'.broad.merged.g.vcf')),'-O',str(o/(label+'.broad.final.vcf')),'-OVI','false'],label+'-genotype')
files=['D2.bam','T4.bam','H6.bam']+[f'{n}.broad.g.vcf' for n in ['D2','T4','H6']]+[f'{n}.broad.{s}' for n in ['DTH','HTD'] for s in ['merged.g.vcf','final.vcf']]
(o/'sha256.json').write_text(json.dumps({n:hashlib.sha256((o/n).read_bytes()).hexdigest() for n in files},indent=2)+'\n')
