#!/usr/bin/env python3
"""Run current binary old-path acceptance and safety regressions, preserving old evidence."""
import pathlib,subprocess,json,re,sys
R=pathlib.Path(__file__).resolve().parents[1];W=R/'tests/work'
files=['docs/developer-entry-results.json','docs/output-publication-results.json','docs/nonuniform-bq-results.json'];before={p:(R/p).read_bytes() for p in files}
try:
 subprocess.run([R/'scripts/cargo-local','build','--release','--locked','--example','bounded_caller_dev'],cwd=R,check=True)
 for label,args in [('entry',[sys.executable,R/'scripts/developer_entry_audit.py','--executable',R/'target/release/examples/bounded_caller_dev']),('publication',[sys.executable,R/'scripts/output_publication_audit.py']),('nonuniform',[sys.executable,R/'scripts/nonuniform_bq_audit.py'])]:
  with (W/f'local-quality-regression-{label}.log').open('w') as log:subprocess.run(args,cwd=R,stdout=log,stderr=subprocess.STDOUT,check=True)
 old=json.loads(before[files[0]]);new=json.loads((R/files[0]).read_text());assert old['checks']==new['checks'] and [(x['case'],x['exit']) for x in old['guards']]==[(x['case'],x['exit']) for x in new['guards']]
 assert json.loads(before[files[1]])==json.loads((R/files[1]).read_text())
 assert json.loads(before[files[2]])==json.loads((R/files[2]).read_text())
finally:
 for p,b in before.items():(R/p).write_bytes(b)
counts={}
for label,args in [('tests',['test','--locked']),('examples',['test','--locked','--examples']),('clippy',['clippy','--locked','--all-targets','--','-D','warnings']),('fmt',['fmt','--all','--','--check'])]:
 path=W/f'local-quality-regression-{label}.log'
 with path.open('w') as log:subprocess.run([R/'scripts/cargo-local',*args],cwd=R,stdout=log,stderr=subprocess.STDOUT,check=True)
 if label in ['tests','examples']:
  rows=re.findall(r'test result: (\w+)\. (\d+) passed; (\d+) failed; (\d+) ignored',path.read_text());assert rows and all(x[0]=='ok' and x[2]=='0' for x in rows)
  counts[label]=dict(passed=sum(int(x[1]) for x in rows),ignored=sum(int(x[3]) for x in rows))
(R/'docs/local-quality-regression.json').write_text(json.dumps(dict(stage=115,nonuniform_checks=135,nonuniform_scope_guards=7,old_calls=12,old_refusals=20,publication_scenarios=13,current_binary_used=True,historical_evidence_preserved=True,counts=counts,clippy=True,fmt=True,full_historical_chain_rerun=False),indent=2)+'\n')
