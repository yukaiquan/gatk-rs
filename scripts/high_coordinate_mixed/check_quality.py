"""Compare pure numeric probes; no VCF or expected final file is read."""
import argparse, hashlib, json, subprocess
from pathlib import Path
p=argparse.ArgumentParser(description=__doc__)
p.add_argument('--jar',type=Path,required=True)
p.add_argument('--checker',type=Path,required=True)
p.add_argument('--output',type=Path,required=True)
a=p.parse_args()
with a.jar.open('rb') as f:
    assert hashlib.file_digest(f,'sha256').hexdigest()=='882e180707e0e6887885853fc486fa54098620fe9a80bdcdaaa655c7e3861365'
a.output.mkdir(exist_ok=False)
j=subprocess.run(['java','-cp',str(a.jar),str(Path(__file__).with_name('QualityProbe.java'))],capture_output=True,text=True,check=True)
r=subprocess.run([str(a.checker.resolve())],capture_output=True,text=True,check=True)
assert j.stdout==r.stdout,(j.stdout,r.stdout)
assert len(j.stdout.splitlines())==8
(a.output/'java.tsv').write_text(j.stdout)
(a.output/'rust.tsv').write_text(r.stdout)
(a.output/'high-QD.log').write_text(j.stderr)
(a.output/'results.json').write_text(json.dumps({'numeric_pairs':8,'QD_high_branch':'Broad observed; Rust rejects >=35; no RNG equivalence claimed','CLI':False},indent=2)+'\n')
print('8 numeric QD/ExcessHet pairs match')
