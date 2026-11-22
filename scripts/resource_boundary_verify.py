#!/usr/bin/env python3
"""Check milestone 110 evidence and absence of runtime/admission changes."""
import pathlib,json,subprocess,hashlib
R=pathlib.Path(__file__).resolve().parents[1]
a=json.loads((R/'docs/resource-boundary-results.json').read_text());b=json.loads((R/'docs/resource-boundary-regression.json').read_text())
assert a['stage']==110 and len(a['checks'])==15 and len(a['builds'])==2
assert a['temporary_directory_removed'] and a['budgets_unchanged'] and not a['CLI_enabled']
assert sum(x['expected_success'] for x in a['checks'])==6
for c in a['checks']:
 assert c['reproducible_result'] and c['input_files_unchanged'] and c['no_output_on_failure'] and c['no_staging']
 assert len(c['results'])==2
 for r in c['results']:assert r['not_killed_by_limit'] and (r['exit']==0)==c['expected_success']
assert b['stage']==110 and b['interval_audit_rerun'] and b['interval_edges_rerun'] and b['selected_results_unchanged']
assert b['counts']=={'tests':{'passed':200,'ignored':6},'examples':{'passed':65,'ignored':0}}
assert b['clippy'] and b['fmt'] and not b['entire_historical_chain_rerun']
base=a['builds'][0]['source_tree']
subprocess.run(['git','diff','--exit-code',base,'--','src','tests','Cargo.toml','Cargo.lock','LICENSE'],cwd=R,check=True)
old=subprocess.check_output(['git','ls-tree','-r','--name-only',base,'docs'],cwd=R,text=True).splitlines()
for p in old:
 if p.endswith('.json'):assert subprocess.check_output(['git','show',f'{base}:{p}'],cwd=R)==(R/p).read_bytes(),p
files=['scripts/resource_boundary_audit.py','scripts/resource_boundary_regression.py','docs/RESOURCE-BOUNDARIES.md','docs/resource-boundary-results.json','docs/resource-boundary-regression.json']
result=dict(stage=110,resource_cases=15,clean_builds=2,successful_executions=12,rejected_executions=18,runtime_and_dependencies_unchanged=True,historical_JSON_unchanged=True,CLI_enabled=False,sha256={p:hashlib.sha256((R/p).read_bytes()).hexdigest() for p in files})
(R/'docs/resource-boundary-verification.json').write_text(json.dumps(result,indent=2)+'\n')
print('Milestone 110 evidence verified')
