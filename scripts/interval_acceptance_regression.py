#!/usr/bin/env python3
"""Preserve prior evidence while rerunning selected caller/failure regressions."""
import pathlib,subprocess,json,sys,re
R=pathlib.Path(__file__).resolve().parents[1];W=R/'tests/work'
paths=subprocess.check_output(['git','ls-files','docs/*.json'],cwd=R,text=True).splitlines();before={p:(R/p).read_bytes() for p in paths}
try:
 for script,args in [('shared_caller_api_audit.py',[]),('inactive_caller_audit.py',['--verify']),('inactive_caller_guards.py',[]),('output_publication_audit.py',[])]:
  with (W/('interval-regression-'+script+'.log')).open('w') as log:subprocess.run([sys.executable,str(R/'scripts'/script),*args],cwd=R,stdout=log,stderr=subprocess.STDOUT,check=True)
 for name in ['shared-caller-api-results.json','inactive-caller-results.json','inactive-caller-guards.json','output-publication-results.json']:
  p='docs/'+name;assert json.loads(before[p])==json.loads((R/p).read_bytes()),name
finally:
 for p,data in before.items():(R/p).write_bytes(data)
counts={}
for label,args in [('tests',['test','--locked']),('examples',['test','--locked','--examples']),('clippy',['clippy','--locked','--all-targets','--','-D','warnings']),('fmt',['fmt','--all','--','--check'])]:
 path=W/('interval-regression-'+label+'.log')
 with path.open('w') as log:subprocess.run([R/'scripts/cargo-local',*args],cwd=R,stdout=log,stderr=subprocess.STDOUT,check=True)
 if label in ['tests','examples']:
  rows=re.findall(r'test result: (\w+)\. (\d+) passed; (\d+) failed; (\d+) ignored',path.read_text());assert rows and all(r[0]=='ok' and r[2]=='0' for r in rows)
  counts[label]=dict(passed=sum(int(r[1]) for r in rows),ignored=sum(int(r[3]) for r in rows))
result=dict(stage=109,prior_active_comparisons=18,prior_profile_checks=7,prior_default_refusals=6,inactive_matrix_checks=112,inactive_guards=7,output_safety_scenarios=13,historical_JSON_restored=True,selected_results_unchanged=True,entire_historical_chain_rerun=False,counts=counts,clippy=True,fmt=True)
(R/'docs/interval-acceptance-regression.json').write_text(json.dumps(result,indent=2)+'\n');print('Selected active/inactive/failure regressions unchanged',counts)
