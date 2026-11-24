#!/usr/bin/env python3
"""Actual original-producer command against immutable previously verified oracle rows."""
import pathlib,json,subprocess,hashlib,argparse
R=pathlib.Path(__file__).resolve().parents[1];p=argparse.ArgumentParser();p.add_argument('--prepared',required=True,type=pathlib.Path);p.add_argument('--baseline',required=True,type=pathlib.Path);p.add_argument('--out',required=True,type=pathlib.Path);a=p.parse_args();F=a.prepared.resolve();B=a.baseline.resolve();O=a.out.resolve();O.mkdir(parents=True,exist_ok=False)
manifest=json.loads((F/'prepared.json').read_text());ex=R/'target/debug/examples/native_cohort_many_dev';checks=[];guards=[]
def rows(p):return [l for l in p.read_text().splitlines() if not l.startswith('#')]
def run(cmd):return subprocess.run(list(map(str,cmd)),capture_output=True,text=True,env={'PATH':''},timeout=120)
def snapshot():return {str(p):hashlib.sha256(p.read_bytes()).hexdigest() for p in O.rglob('*') if p.is_file()}
for name,c in manifest.items():
 if name.endswith(('_six','_zero')):continue
 d=F/name
 for n,h in c['hashes'].items():assert hashlib.sha256((d/n).read_bytes()).hexdigest()==h
 for order in [c['samples'],c['samples'][::-1]]:
  key=''.join(order)
  for mode,label in [('merge-mixed','g'),('joint-mixed','')]:
   expected=B/name/(key+('.original.g.vcf' if label else '.original.vcf'));dest=O/(name+key+mode+'.vcf');cmd=[ex,mode,d/'ref.fa',dest,*[d/(s+'.g.vcf') for s in order]];r=run(cmd);assert r.returncode==0,r.stderr;assert rows(dest)==rows(expected),(name,key,mode);checks.append({'case':name,'order':order,'mode':mode,'rows':len(rows(dest)),'original_sha256':hashlib.sha256(expected.read_bytes()).hexdigest()})
   before=snapshot();r=run(cmd);assert r.returncode==2 and snapshot()==before;guards.append({'case':name+key+mode,'error':r.stderr.strip()})
(O/'results.json').write_text(json.dumps({'comparisons':checks,'guards':guards,'oracle':'previous pinned original full commands, input hashes reverified; original commands not rerun here'},indent=2)+'\n');print('PASS',len(checks),'old entry comparisons',len(guards),'no-overwrite guards')
