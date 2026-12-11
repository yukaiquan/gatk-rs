"""Pinned Broad final genotyping from independently generated deletion pair."""
import argparse,hashlib,json,subprocess
from pathlib import Path
p=argparse.ArgumentParser(description=__doc__)
for k in ('fixture','baseline','jar','output'):p.add_argument('--'+k,type=Path,required=True)
a=p.parse_args();o=a.output.resolve();b=a.baseline.resolve()
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
assert sha(a.jar)=='882e180707e0e6887885853fc486fa54098620fe9a80bdcdaaa655c7e3861365'
for n,h in json.loads(Path(__file__).with_name('deletion-pair-v1-sha256.json').read_text()).items():assert sha(b/n)==h
for n,h in json.loads(Path(__file__).with_name('hexaploid-caller-sha256.json').read_text())['inputs'].items():assert sha(a.fixture/n)==h
o.mkdir(exist_ok=False);commands=[]
for label in ('DR','RD'):
 cmd=['java','-Xmx512m','-jar',str(a.jar.resolve()),'GenotypeGVCFs','-R',str((a.fixture/'ref.fa').resolve()),'-V',str(b/(label+'.broad.g.vcf')),'-O',str(o/(label+'.final.vcf')),'-OVI','false'];commands.append(cmd)
 with (o/(label+'.log')).open('w') as f:subprocess.run(cmd,stdout=f,stderr=f,check=True)
(o/'commands.json').write_text(json.dumps(commands,indent=2)+'\n');(o/'sha256.json').write_text(json.dumps({p.name:sha(p) for p in o.glob('*.vcf')},indent=2)+'\n')
