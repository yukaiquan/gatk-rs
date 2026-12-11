"""Compare independent numeric Rust insertion evidence; oracle never enters Rust."""
import argparse, ast, hashlib, json, os, subprocess
from pathlib import Path
p=argparse.ArgumentParser(description=__doc__)
for n in ('fixture','baseline','binary','output'):p.add_argument('--'+n,type=Path,required=True)
a=p.parse_args();o=a.output.resolve();o.mkdir(exist_ok=False);b=a.baseline.resolve()
locked=json.loads((b/'results.json').read_text())
for n,h in locked['hashes'].items():assert hashlib.sha256((b/n).read_bytes()).hexdigest()==h
ref=a.fixture.resolve()/'ref.fa'
with ref.open('rb') as f:assert hashlib.file_digest(f,'sha256').hexdigest()=='f3515e4ddd1dcd2856b20d8e2548ed319cb4eeab856cdc6a46a80992da02ad95'
c=[str(a.binary.resolve()),str(ref),str(b/'SIXINS.bam'),locked['geometry']['interval']]
q=subprocess.run(c,capture_output=True,text=True,env=os.environ|{'PATH':''})
(o/'numeric.tsv').write_text(q.stdout);(o/'numeric.log').write_text(q.stderr)
assert q.returncode==0,q.stderr
assert 'full reference audits: 1' in q.stderr
v=[r.split('\t') for r in locked['SIXINS']['Broad_rows'] if r.split('\t')[4]!='<NON_REF>'];assert len(v)==1
v=v[0];f=dict(zip(v[8].split(':'),v[9].split(':')))
x=q.stdout.splitlines()[1].split('\t')
actual={'POS':int(x[0]),'REF':x[1],'ALT':x[2],'GT':ast.literal_eval(x[3]),'GQ':int(x[4]),'AD':ast.literal_eval(x[5]),'PL':ast.literal_eval(x[6]),'DP':int(x[7])}
expected={'POS':int(v[1]),'REF':v[3],'ALT':v[4].split(',')[0],'GT':list(map(int,f['GT'].split('/'))),'GQ':int(f['GQ']),'AD':list(map(int,f['AD'].split(','))),'PL':list(map(int,f['PL'].split(','))),'DP':int(f['DP'])}
assert actual==expected,(actual,expected)
negative=c.copy();negative[2]=str(b/'INSREF.bam')
r=subprocess.run(negative,capture_output=True,text=True,env=os.environ|{'PATH':''})
assert r.returncode!=0 and not r.stdout and 'insertion evidence missing' in r.stderr
report={'matched':actual,'PL_count':len(actual['PL']),'audits':1,'no_insertion_rejected':r.stderr.strip(),'gVCF_emission_verified':False,'unverified':['QUAL/INFO emitter','reference confidence blocks','complete insertion gVCF'],'commands':[c,negative],'oracle_role':'comparison only after Rust process exits'}
(o/'results.json').write_text(json.dumps(report,indent=2)+'\n');print(json.dumps(report))
