#!/usr/bin/env python3
"""Rerun the historical full-command/guard chain through the shared caller API."""
import json,pathlib,subprocess,sys
R=pathlib.Path(__file__).resolve().parents[1]
paths=subprocess.check_output(['git','ls-files','docs/*.json'],cwd=R,text=True).splitlines()
old={p:(R/p).read_bytes() for p in paths}
try:
 for script in ['output_publication_regression.py','output_publication_audit.py']:
  with (R/'tests/work'/('shared-caller-'+script+'.log')).open('w') as log:
   subprocess.run([sys.executable,str(R/'scripts'/script)],cwd=R,stdout=log,stderr=subprocess.STDOUT,check=True)
 regression=json.loads((R/'docs/output-publication-regression.json').read_text())
 output=json.loads((R/'docs/output-publication-results.json').read_text())
 assert regression['all_comparisons_unchanged'] and regression['historical_reports_restored']
 assert output['normal_failure_rollback_verified'] and output['temporary_fixture_removed']
 result=dict(stage=107,historical_regression=regression,actual_output_scenarios=len(output['checks']),normal_failure_rollback_verified=True,historical_reports_restored=True)
finally:
 for p,data in old.items():(R/p).write_bytes(data)
(R/'docs/shared-caller-regression.json').write_text(json.dumps(result,indent=2)+'\n')
print('Shared caller historical command, refusal and output regressions passed')
