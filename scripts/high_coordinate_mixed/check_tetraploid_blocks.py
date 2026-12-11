"""Exact reference-block comparison; Rust receives BAM/FASTA only, no oracle."""
import argparse,hashlib,json,os,subprocess
from pathlib import Path
import pysam
p=argparse.ArgumentParser(description=__doc__)
for k in ('fixture','oracle','checker','output'):p.add_argument('--'+k,type=Path,required=True)
a=p.parse_args();w=a.fixture.resolve();o=a.output.resolve();m=json.loads(Path(__file__).with_name('tetraploid-blocks-sha256.json').read_text())
for n,h in m['inputs'].items():assert hashlib.sha256((w/n).read_bytes()).hexdigest()==h,n
assert hashlib.sha256(a.oracle.read_bytes()).hexdigest()==m['oracle_sha256'];o.mkdir(exist_ok=False)
cmd=[str(a.checker.resolve()),str(w/'ref.fa'),str(w/'A.bam'),'artificialHigh:900-1400'];q=subprocess.run(cmd,env=os.environ|{'PATH':''},capture_output=True,text=True,check=True);(o/'rust.tsv').write_text(q.stdout)
with pysam.VariantFile(str(a.oracle)) as v:
 records=[r for r in v if r.alts==('<NON_REF>',)]
 expected=['\t'.join(map(str,[r.pos,r.stop,r.samples['A']['DP'],r.samples['A']['GQ'],r.samples['A']['MIN_DP'],','.join(map(str,r.samples['A']['PL']))])) for r in records]
assert q.stdout.splitlines()==expected and len(records)==21
assert all(len(r.samples['A']['PL'])==5 for r in records)
assert any(r.samples['A']['MIN_DP']==0 for r in records)
assert any(r.samples['A']['MIN_DP']>0 for r in records)
assert any(0<r.samples['A']['MIN_DP']<10 for r in records)
assert records[0].pos==900 and records[-1].stop==1400
assert all(not(r.pos<=1169<=r.stop) for r in records)
# No partial stdout from rejected geometry.
bad=cmd[:-1]+['artificialHigh:1145-1190'];q=subprocess.run(bad,env=os.environ|{'PATH':''},capture_output=True,text=True);assert q.returncode!=0 and q.stdout==''
r={'blocks_exact':21,'matched':['start','END inclusive','DP','MIN_DP','GQ','PL[5]'],'covered_low_and_zero_depth':True,'SNP_excluded':True,'no_gvcf_emitted':True,'unverified':['tetraploid QUAL/INFO','complete gVCF','CLI admission']}
(o/'results.json').write_text(json.dumps(r,indent=2)+'\n');print(json.dumps(r))
