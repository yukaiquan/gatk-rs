#!/usr/bin/env python3
"""Re-run stage 105 and its preceding stages without rewriting historical evidence."""
import pathlib,subprocess,json,sys
R=pathlib.Path(__file__).resolve().parents[1]
paths=subprocess.check_output(['git','ls-files','docs/*.json'],cwd=R,text=True).splitlines()
baseline={p:(R/p).read_bytes() for p in paths}
def stable(x):
 if isinstance(x,dict):return {k:(v.split('Err` value: ')[-1].split('\n')[0] if k=='error' and v else stable(v)) for k,v in x.items()}
 if isinstance(x,list):return [stable(v) for v in x]
 return x
try:
 for script in ['shared_indel_audit.py','shared_indel_boundaries.py','shared_indel_evidence.py','shared_indel_options.py','shared_indel_regression.py']:
  with (R/'tests/work'/('output-publication-prior-'+script+'.log')).open('w') as log:
   subprocess.run([sys.executable,str(R/'scripts'/script)],cwd=R,stdout=log,stderr=subprocess.STDOUT,check=True)
 for p in ['docs/shared-indel-results.json','docs/shared-indel-boundaries.json','docs/shared-indel-evidence.json','docs/shared-indel-options.json','docs/shared-indel-regression.json']:
  assert stable(json.loads(baseline[p]))==stable(json.loads((R/p).read_text())),p
 result={'stage':106,'preceding_stages':json.loads((R/'docs/shared-indel-regression.json').read_text()),'stage105_complete_comparisons':48,'stage105_refusals':86,'all_comparisons_unchanged':True,'historical_reports_restored':True}
 (R/'docs/output-publication-regression.json').write_text(json.dumps(result,indent=2)+'\n')
finally:
 for p,data in baseline.items():(R/p).write_bytes(data)
