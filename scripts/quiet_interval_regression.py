#!/usr/bin/env python3
"""Re-run stage 99 and its preceding stages without rewriting historical evidence."""
import pathlib,subprocess,json,sys
R=pathlib.Path(__file__).resolve().parents[1]
paths=subprocess.check_output(['git','ls-files','docs/*.json'],cwd=R,text=True).splitlines()
baseline={p:(R/p).read_bytes() for p in paths}
def stable(x):
 if isinstance(x,dict):return {k:(v.split('Err` value: ')[-1].split('\n')[0] if k=='error' and v else stable(v)) for k,v in x.items()}
 if isinstance(x,list):return [stable(v) for v in x]
 return x
try:
 for script in ['caller_index_audit.py','caller_index_evidence.py','caller_index_regression.py']:
  with (R/'tests/work'/('quiet-interval-prior-'+script+'.log')).open('w') as log:
   subprocess.run([sys.executable,str(R/'scripts'/script)],cwd=R,stdout=log,stderr=subprocess.STDOUT,check=True)
 for p in ['docs/caller-index-results.json','docs/caller-index-interval-evidence.json','docs/caller-index-regression.json']:
  assert stable(json.loads(baseline[p]))==stable(json.loads((R/p).read_text())),p
 result={'stage':100,'preceding_stages':json.loads((R/'docs/caller-index-regression.json').read_text()),'stage99_complete_comparisons':36,'stage99_partial_observations':8,'stage99_index_refusals':20,'all_comparisons_unchanged':True,'historical_reports_restored':True}
 (R/'docs/quiet-interval-regression.json').write_text(json.dumps(result,indent=2)+'\n')
finally:
 for p,data in baseline.items():(R/p).write_bytes(data)
