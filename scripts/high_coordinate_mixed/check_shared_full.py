"""Independent full-row joint-SNP diagnostic comparison; oracle is comparison only."""
import argparse, hashlib, json, os, subprocess
import pysam
from pathlib import Path
p=argparse.ArgumentParser(description=__doc__)
for n in ('fixture','evidence','binary','output'): p.add_argument('--'+n,type=Path,required=True)
a=p.parse_args();out=a.output.resolve();out.mkdir(exist_ok=False);f=a.fixture.resolve()
locks=json.loads(Path(__file__).with_name('caller-cold-sha256.json').read_text())
for n,h in locks['inputs'].items(): assert hashlib.sha256((f/n).read_bytes()).hexdigest()==h
report={}
def normalized(line):
 c=line.split('\t'); c[7]=';'.join(sorted(c[7].split(';')));return c
for key,dirname in [('cis','public-shared-snps-v1'),('trans','public-trans-control-v1'),('unlinked','public-unlinked-control-v1')]:
 case=a.evidence.resolve()/dirname;m=json.loads((case/'results.json').read_text())
 for n,h in m['input_sha256'].items(): assert hashlib.sha256((case/n).read_bytes()).hexdigest()==h
 output=out/(key+'.g.vcf');cmd=[str(a.binary.resolve()),str(case/'shared.bam'),str(f/'ref.fa'),'artificialHigh:900-1400',str(output)]
 q=subprocess.run(cmd,capture_output=True,text=True,env=os.environ|{'PATH':''})
 r={'returncode':q.returncode,'stderr':q.stderr};report[key]=r
 if q.returncode: continue
 actual=[x for x in output.read_text().splitlines() if not x.startswith('#')]
 # Broad is not opened until the independent Rust computation has completed.
 expected=[x for x in (case/'Broad.g.vcf').read_text().splitlines() if not x.startswith('#')]
 assert expected == m['runs']['Broad']['rows'], 'frozen oracle changed'
 with pysam.VariantFile(str(output)) as v: assert len(list(v)) == len(actual)
 r['htslib_readback']=True
 r['counts']=[len(actual),len(expected)];r['byte_equal']=actual==expected
 r['differences']=[{'row':i+1,'Rust':x,'Broad':y} for i,(x,y) in enumerate(zip(actual,expected)) if normalized(x)!=normalized(y)]
 r['equal']=len(actual)==len(expected) and not r['differences']
 before=output.read_bytes();q=subprocess.run(cmd,capture_output=True,text=True);assert q.returncode==2 and output.read_bytes()==before
 r['no_clobber']=True
# Independent malformed and unsupported-input controls, before publication.
negative={}
for label,bam in [('single-snp',f/'A.bam'),('corrupt',out/'corrupt.bam')]:
 if label=='corrupt': bam.write_bytes(b'not a BAM')
 dest=out/(label+'.g.vcf')
 q=subprocess.run([str(a.binary.resolve()),str(bam),str(f/'ref.fa'),'artificialHigh:900-1400',str(dest)],capture_output=True,text=True)
 assert q.returncode==2 and not dest.exists()
 negative[label]=q.stderr.strip()
(out/'negative.json').write_text(json.dumps(negative,indent=2)+'\n')
(out/'results.json').write_text(json.dumps(report,indent=2)+'\n');print(json.dumps(report,indent=2))
assert all(r.get('equal',False) for r in report.values())
