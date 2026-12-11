"""Independent pinned Broad Caller/Combine on two existing artificial BAMs."""
import argparse,hashlib,json,subprocess,shutil
from pathlib import Path
p=argparse.ArgumentParser(description=__doc__)
for k in ('fixture','deletion','reference','jar','output'):p.add_argument('--'+k,type=Path,required=True)
a=p.parse_args();o=a.output.resolve()
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
assert sha(a.jar)=='882e180707e0e6887885853fc486fa54098620fe9a80bdcdaaa655c7e3861365'
assert sha(a.deletion/'DEL.bam')=='e642e3fdc6d37e344fd56e5820ae52deee3ac2f81c3d160ccf784baaabd0b5bd'
m=json.loads(Path(__file__).with_name('reference-contributor-v1-sha256.json').read_text())
# Existing hash-locked reference BAM; no new read geometry or altered gVCF.
expected=m.get('D2.bam',m.get('inputs',{}).get('D2.bam'))
assert expected and sha(a.reference/'D2.bam')==expected
for n,h in json.loads(Path(__file__).with_name('hexaploid-caller-sha256.json').read_text())['inputs'].items():assert sha(a.fixture/n)==h
o.mkdir(exist_ok=False);commands=[]
for name,path in [('DEL',a.deletion/'DEL.bam'),('D2',a.reference/'D2.bam')]:
 shutil.copyfile(path,o/(name+'.bam'));shutil.copyfile(Path(str(path)+'.bai'),o/(name+'.bam.bai'))
 cmd=['java','-Xmx512m','-jar',str(a.jar.resolve()),'HaplotypeCaller','-R',str((a.fixture/'ref.fa').resolve()),'-I',str(o/(name+'.bam')),'-L','artificialHigh:900-1400','--sample-ploidy','2','-ERC','GVCF','-O',str(o/(name+'.broad.g.vcf')),'-OVI','false'];commands.append(cmd)
 with (o/(name+'.log')).open('w') as f:subprocess.run(cmd,stdout=f,stderr=f,check=True)
for label,names in [('DR',['DEL','D2']),('RD',['D2','DEL'])]:
 cmd=['java','-Xmx512m','-jar',str(a.jar.resolve()),'CombineGVCFs','-R',str((a.fixture/'ref.fa').resolve())]
 for n in names:cmd+=['-V',str(o/(n+'.broad.g.vcf'))]
 cmd+=['-O',str(o/(label+'.broad.g.vcf')),'-OVI','false'];commands.append(cmd)
 with (o/(label+'.log')).open('w') as f:subprocess.run(cmd,stdout=f,stderr=f,check=True)
(o/'commands.json').write_text(json.dumps(commands,indent=2)+'\n')
(o/'sha256.json').write_text(json.dumps({p.name:sha(p) for p in o.iterdir() if p.suffix in ('.bam','.bai','.vcf')},indent=2)+'\n')
