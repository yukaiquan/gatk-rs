#!/usr/bin/env python3
"""Run every existing standalone verification runner serially; no fixture races.
Requires the pinned oracle and previously fetched original assets in upstream/.
Fetchers and fixture-only modules are deliberately excluded.
"""
import hashlib,json,os,pathlib,subprocess,sys,time
root=pathlib.Path(__file__).resolve().parents[1];logs=root/'tests/work/full-regression';logs.mkdir(parents=True,exist_ok=True)
excluded={'fetch-oracle.py','full_regression.py','bam_fixtures.py','fasta_fixtures.py'}
# Original asset preparation and producers precede consumers; all others run once.
priority=['upstream_countvariants.py','bam_count_safety.py','bam_count_differential.py','fasta_differential.py','pileup_differential.py','pileup_real_differential.py','bai_differential.py','csi_differential.py','csi_safety.py']
names=[n for n in priority if (root/'scripts'/n).exists()]+[p.name for p in sorted((root/'scripts').glob('*.py')) if p.name not in excluded and p.name not in priority]
env=os.environ.copy();env['JDK_JAVA_OPTIONS']='-XX:-UsePerfData'
resume='--resume' in sys.argv
forced={arg.split('=',1)[1] for arg in sys.argv if arg.startswith('--rerun=')}
report_path=root/'docs/full-regression-results.json'
old={r['script']:r for r in json.loads(report_path.read_text())} if resume and report_path.exists() else {}
# Rebuild legacy runners' release binary, and never resume results from changed
# implementation, fixture definitions, or runner code.
with (logs/'release-build.log').open('wb') as output:
 subprocess.run([str(root/'scripts/cargo-local'),'build','--release','--locked'],cwd=root,stdout=output,stderr=subprocess.STDOUT,check=True)
source=hashlib.sha256()
for path in sorted((root/'src').rglob('*.rs'))+[root/'Cargo.toml',root/'Cargo.lock']:
 source.update(str(path.relative_to(root)).encode());source.update(path.read_bytes())
verification=hashlib.sha256(source.digest())
for path in sorted((root/'scripts').glob('*.py'))+[root/'scripts/cargo-local']+sorted(p for p in (root/'tests').iterdir() if p.is_file()):
 verification.update(str(path.relative_to(root)).encode());verification.update(path.read_bytes())
report=[]
for name in names:
 prior=old.get(name)
 if prior and prior['exit']==0 and name not in forced and prior.get('verification_sha256')==verification.hexdigest():
  report.append(prior);continue
 attempts=prior.get('previous_attempts',[])+[{k:v for k,v in prior.items() if k!='previous_attempts'}] if prior else []
 start=time.monotonic();log=logs/(name+('.attempt'+str(len(attempts)+1) if attempts else '')+'.log')
 with log.open('wb') as output:
  try:result=subprocess.run(['python',str(root/'scripts'/name)],cwd=root,env=env,stdout=output,stderr=subprocess.STDOUT,timeout=1800);code=result.returncode
  except subprocess.TimeoutExpired:code=124
 row=dict(script=name,exit=code,seconds=round(time.monotonic()-start,2),log=str(log.relative_to(root)),script_sha256=hashlib.sha256((root/'scripts'/name).read_bytes()).hexdigest(),source_sha256=source.hexdigest(),verification_sha256=verification.hexdigest())
 if attempts:row['previous_attempts']=attempts
 report.append(row)
 report_path.write_text(json.dumps(report,indent=2)+'\n')
 print(f'{len(report)}/{len(names)} {name}: {code}',flush=True)
report_path.write_text(json.dumps(report,indent=2)+'\n')
assert all(r['exit']==0 for r in report),[r for r in report if r['exit']]
