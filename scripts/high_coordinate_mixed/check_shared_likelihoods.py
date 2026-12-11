"""Compare joint Rust likelihood/phase diagnostics; never generate calls from oracle."""
import argparse,ast,hashlib,json,os,subprocess
from pathlib import Path
p=argparse.ArgumentParser(description=__doc__)
for n in ('fixture','case','probe','output'):p.add_argument('--'+n,type=Path,required=True)
a=p.parse_args();f=a.fixture.resolve();case=a.case.resolve();out=a.output.resolve();out.mkdir(exist_ok=False)
manifest=json.loads((case/'results.json').read_text())
for n,h in manifest['input_sha256'].items():assert hashlib.sha256((case/n).read_bytes()).hexdigest()==h
locks=json.loads(Path(__file__).with_name('caller-cold-sha256.json').read_text())
for n,h in locks['inputs'].items():assert hashlib.sha256((f/n).read_bytes()).hexdigest()==h
cmd=[str(a.probe.resolve()),str(case/'shared.bam'),str(f/'ref.fa'),'artificialHigh:900-1400']
q=subprocess.run(cmd,capture_output=True,text=True,env=os.environ|{'PATH':''});(out/'probe.log').write_text(q.stdout+q.stderr);assert q.returncode==0,q.stderr
actual={};phases={}
for line in q.stdout.splitlines():
 c=line.split('\t')
 if c[0]=='SITE':actual[int(c[1])]={'REF':c[2],'ALT':c[3],'GT':ast.literal_eval(c[4][5:-1]),'GQ':int(c[5]),'AD':ast.literal_eval(c[6][5:-1]),'PL':list(map(int,c[7].split(',')))}
 if c[0]=='PHASE':phases[int(c[1])]=dict(zip(('GT','PGT','PID','PS'),c[2:]))
# Open the independent oracle only after Rust has finished computing.
comparisons=[]
for line in (case/'Broad.g.vcf').read_text().splitlines():
 if line.startswith('#'):continue
 c=line.split('\t')
 if c[4]=='<NON_REF>':continue
 sample=dict(zip(c[8].split(':'),c[9].split(':')));pos=int(c[1]);r=actual[pos]
 expected={'REF':c[3],'ALT':c[4].split(',')[0],'GT':sorted(map(int,sample['GT'].replace('|','/').split('/'))),'GQ':int(sample['GQ']),'AD':list(map(int,sample['AD'].split(','))),'PL':list(map(int,sample['PL'].split(',')))}
 phase={k:sample.get(k,'.') for k in ('GT','PGT','PID','PS')}
 comparisons.append({'position':pos,'Rust':r,'Broad':expected,'phase_Rust':phases[pos],'phase_Broad':phase,'equal':r==expected and phases[pos]==phase})
report={'comparisons':comparisons,'all_equal':all(x['equal'] for x in comparisons),'windows':sum(l.startswith('WINDOW\t') for l in q.stdout.splitlines()),'haplotypes':sum(l.startswith('HAP\t') for l in q.stdout.splitlines()),'not_full_vcf':True}
(out/'results.json').write_text(json.dumps(report,indent=2)+'\n');print(json.dumps(report));assert report['all_equal']
