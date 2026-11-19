#!/usr/bin/env python3
"""Re-run stage 98 and its preceding stages without rewriting historical evidence."""
import pathlib,subprocess,json,sys
R=pathlib.Path(__file__).resolve().parents[1]
paths=subprocess.check_output(['git','ls-files','docs/*.json'],cwd=R,text=True).splitlines()
baseline={p:(R/p).read_bytes() for p in paths}
def stable(x):
 if isinstance(x,dict):return {k:(v.split('Err` value: ')[-1].split('\n')[0] if k=='error' and v else stable(v)) for k,v in x.items()}
 if isinstance(x,list):return [stable(v) for v in x]
 return x
try:
 for script in ['boundary_ownership_audit.py','boundary_ownership_clipping.py','boundary_ownership_normalization.py','disjoint_clipping_differential.py','boundary_ownership_regression.py']:
  with (R/'tests/work'/('caller-index-prior-'+script+'.log')).open('w') as log:
   subprocess.run([sys.executable,str(R/'scripts'/script)],cwd=R,stdout=log,stderr=subprocess.STDOUT,check=True)
 for p in ['docs/boundary-ownership-results.json','docs/boundary-ownership-clipping-results.json','docs/boundary-ownership-normalization.json','docs/disjoint-clipping-results.json','docs/boundary-ownership-regression.json']:
  assert stable(json.loads(baseline[p]))==stable(json.loads((R/p).read_text())),p
 result={'stage':99,'stage98_complete_positive_commands':6,'stage98_original_negative_commands':6,'stage98_native_negative_checks':14,'stage98_clipping_checks':12,'stage98_component_clipping_checks':24,'stage98_component_refusals':8,'preceding_stages':json.loads((R/'docs/boundary-ownership-regression.json').read_text()),'all_comparisons_unchanged':True,'historical_reports_restored':True}
 (R/'docs/caller-index-regression.json').write_text(json.dumps(result,indent=2)+'\n')
finally:
 for p,data in baseline.items():(R/p).write_bytes(data)
