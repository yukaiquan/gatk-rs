"""Compare BAM-driven Rust tetraploid likelihood stage against real Broad output."""
import argparse,hashlib,json,os,subprocess
from pathlib import Path
import pysam
p=argparse.ArgumentParser(description=__doc__)
for k in ('fixture','oracle','checker','output'):p.add_argument('--'+k,type=Path,required=True)
a=p.parse_args();m=json.loads(Path(__file__).with_name('tetraploid-caller-sha256.json').read_text());w=a.fixture.resolve();o=a.output.resolve()
for n,h in m['inputs'].items():assert hashlib.sha256((w/n).read_bytes()).hexdigest()==h,n
assert hashlib.sha256(a.oracle.read_bytes()).hexdigest()==m['oracle_sha256'];o.mkdir(exist_ok=False)
cmd=[str(a.checker.resolve()),str(w/'ref.fa'),str(w/'A.bam'),'artificialHigh:900-1400']
q=subprocess.run(cmd,env=os.environ|{'PATH':''},capture_output=True,text=True,check=True);(o/'rust.tsv').write_text(q.stdout)
f=q.stdout.strip().split('\t');assert len(f)==7
with pysam.VariantFile(str(a.oracle)) as v:events=[r for r in v if r.alts!=('<NON_REF>',)]
assert len(events)==1;r=events[0];s=r.samples['A'];assert (int(f[0]),f[1],f[2])==(r.pos,r.ref,r.alts[0]);assert tuple(map(int,f[3].split('/')))==s['GT'];assert int(f[4])==s['GQ'];assert tuple(map(int,f[5].split(',')))==s['AD'];assert tuple(map(int,f[6].split(',')))==s['PL'];assert len(s['PL'])==15
r={'stage':'Rust BAM -> discovered assembly/PairHMM matrix -> 4-ploid NON_REF likelihoods','matched':['POS','REF','ALT','GT','GQ','AD','PL (15 exact integers)'],'gvcf_emitted':False,'not_verified':['QUAL/INFO','tetraploid reference block PL/GQ/END','full four-ploid Caller','public CLI'],'runtime_PATH':'empty'}
(o/'results.json').write_text(json.dumps(r,indent=2)+'\n');print(json.dumps(r))
