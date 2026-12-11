"""Independent Broad oracle for a third, empty six-ploid artificial sample."""
import argparse,hashlib,json,subprocess
from pathlib import Path
import pysam
p=argparse.ArgumentParser()
for n in ('fixture','previous','jar','output'):p.add_argument('--'+n,type=Path,required=True)
a=p.parse_args();f=a.fixture.resolve();old=a.previous.resolve();out=a.output.resolve();out.mkdir(exist_ok=False)
def sha(p):
 with p.open('rb') as h:return hashlib.file_digest(h,'sha256').hexdigest()
for m in ['input-sha256.json','sha256.json']:
 for n,h in json.loads((f/m).read_text()).items():assert sha(f/n)==h
assert sha(a.jar)=='882e180707e0e6887885853fc486fa54098620fe9a80bdcdaaa655c7e3861365'
name='EMPTY6'
header={'HD':{'VN':'1.6','SO':'coordinate'},'SQ':[{'SN':'artificialHigh','LN':536872912}],'RG':[{'ID':name,'SM':name,'PL':'ILLUMINA'}]}
with pysam.AlignmentFile(str(out/'EMPTY6.bam'),'wb',header=header):pass
pysam.index('-c',str(out/'EMPTY6.bam'))
commands=[];java=['java','-Xmx512m','-jar',str(a.jar.resolve())]
def run(cmd,label):
 commands.append(cmd);r=subprocess.run(cmd,capture_output=True,text=True);(out/(label+'.log')).write_text(r.stdout+r.stderr);assert r.returncode==0,r.stderr
run(java+['HaplotypeCaller','-R',str(f/'ref.fa'),'-I',str(out/'EMPTY6.bam'),'-L','artificialHigh:536871312-536872312','-ERC','GVCF','--sample-ploidy','6','-O',str(out/'EMPTY6.g.vcf'),'-OVI','false'],'Caller')
rows=lambda p:[l for l in p.read_text().splitlines() if not l.startswith('#')]
inputs={'TWO':f/'TWO-full.g.vcf','REF':f/'REF-full.g.vcf','EMPTY6':out/'EMPTY6.g.vcf'}
results=[]
for order in [('TWO','REF','EMPTY6'),('EMPTY6','TWO','REF'),('REF','EMPTY6','TWO'),('TWO','REF')]:
 label='-'.join(order);m=out/(label+'.g.vcf');v=out/(label+'.vcf')
 run(java+['CombineGVCFs','-R',str(f/'ref.fa')]+sum([['-V',str(inputs[s])] for s in order],[])+['-O',str(m),'-OVI','false'],'merge-'+label)
 run(java+['GenotypeGVCFs','-R',str(f/'ref.fa'),'-V',str(m),'-O',str(v),'-OVI','false'],'final-'+label)
 if len(order)==2:
  assert rows(m)==rows(old/'Broad-TWO-REF.g.vcf');assert rows(v)==rows(old/'Broad-TWO-REF.vcf')
 results.append({'order':order,'merge_rows':len(rows(m)),'final_rows':rows(v),'header':next(l for l in v.read_text().splitlines() if l.startswith('#CHROM'))})
report={'empty_caller_rows':rows(out/'EMPTY6.g.vcf'),'orders':results,'old_pair_unchanged':True,'Rust_tested':False}
(out/'results.json').write_text(json.dumps(report,indent=2)+'\n');(out/'commands.json').write_text(json.dumps(commands,indent=2)+'\n');(out/'sha256.json').write_text(json.dumps({p.name:sha(p) for p in out.iterdir() if p.suffix in ['.bam','.csi','.vcf']},indent=2)+'\n');print(json.dumps(report))
