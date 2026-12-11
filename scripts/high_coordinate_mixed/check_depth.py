"""Eight pure numeric cases against pinned Broad's actual cleanup method."""
from pathlib import Path
import argparse, hashlib, json, subprocess
p=argparse.ArgumentParser(description=__doc__)
for key in ('jar','checker','output'):p.add_argument('--'+key,type=Path,required=True)
a=p.parse_args()
with a.jar.open('rb') as f: assert hashlib.file_digest(f,'sha256').hexdigest()=='882e180707e0e6887885853fc486fa54098620fe9a80bdcdaaa655c7e3861365'
a.output.mkdir(exist_ok=False)
def run(cmd,name):
    q=subprocess.run(list(map(str,cmd)),capture_output=True,text=True)
    (a.output/(name+'.tsv')).write_text(q.stdout);(a.output/(name+'.log')).write_text(q.stderr)
    assert q.returncode==0,q.stderr
    return q.stdout
java=run(['java','-cp',a.jar.resolve(),Path(__file__).with_name('DepthProbe.java').resolve()],'java')
rust=run([a.checker.resolve()],'rust')
assert len(java.splitlines())==8 and java==rust
report={'comparisons':8,'equality':'exact DP and AD including missing','cases':['existing AD','covered missing AD','zero depth','absent depth','MIN_DP override','nonvariant','multiallelic star','heterozygous missing AD']}
(a.output/'results.json').write_text(json.dumps(report,indent=2)+'\n');print(json.dumps(report))
