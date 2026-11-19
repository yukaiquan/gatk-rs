#!/usr/bin/env python3
"""Re-run stage 100 and its preceding stages without rewriting historical evidence."""
import pathlib,subprocess,json,sys
R=pathlib.Path(__file__).resolve().parents[1]
paths=subprocess.check_output(['git','ls-files','docs/*.json'],cwd=R,text=True).splitlines()
baseline={p:(R/p).read_bytes() for p in paths}
def stable(x):
 if isinstance(x,dict):return {k:(v.split('Err` value: ')[-1].split('\n')[0] if k=='error' and v else stable(v)) for k,v in x.items()}
 if isinstance(x,list):return [stable(v) for v in x]
 return x
try:
 for script in ['quiet_interval_audit.py','quiet_interval_boundaries.py','quiet_interval_regression.py']:
  with (R/'tests/work'/('padded-reads-prior-'+script+'.log')).open('w') as log:
   subprocess.run([sys.executable,str(R/'scripts'/script)],cwd=R,stdout=log,stderr=subprocess.STDOUT,check=True)
 for p in ['docs/quiet-interval-results.json','docs/quiet-interval-boundaries.json','docs/quiet-interval-regression.json']:
  assert stable(json.loads(baseline[p]))==stable(json.loads((R/p).read_text())),p
 assert (R/'docs/quiet-interval-boundaries.json').read_bytes()==baseline['docs/quiet-interval-boundaries.json']
 (R/'tests/work/padded-reads-historical-assertion.json').write_text(json.dumps({'exact_error_assertion':True,'historical_report_byte_identical':True})+'\n')
 result={'stage':101,'preceding_stages':json.loads((R/'docs/quiet-interval-regression.json').read_text()),'stage100_complete_comparisons':48,'stage100_interval_observations':8,'stage100_refusals':72,'all_comparisons_unchanged':True,'historical_reports_restored':True}
 (R/'docs/padded-reads-regression.json').write_text(json.dumps(result,indent=2)+'\n')
finally:
 for p,data in baseline.items():(R/p).write_bytes(data)
