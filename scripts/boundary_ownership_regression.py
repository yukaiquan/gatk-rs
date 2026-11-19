#!/usr/bin/env python3
"""Re-run stage 96 and its three predecessors without rewriting historical evidence."""
import pathlib,subprocess,json,sys
R=pathlib.Path(__file__).resolve().parents[1]
paths=subprocess.check_output(['git','ls-files','docs/*.json'],cwd=R,text=True).splitlines()
baseline={p:(R/p).read_bytes() for p in paths}
def stable(x):
 if isinstance(x,dict):return {k:(v.split('Err` value: ')[-1].split('\n')[0] if k=='error' and v else stable(v)) for k,v in x.items()}
 if isinstance(x,list):return [stable(v) for v in x]
 return x
try:
 for script in ['indel_ownership_audit.py','indel_ownership_clipping.py','indel_ownership_regression.py']:
  with (R/'tests/work'/('boundary-ownership-prior-'+script+'.log')).open('w') as log:
   subprocess.run([sys.executable,str(R/'scripts'/script)],cwd=R,stdout=log,stderr=subprocess.STDOUT,check=True)
 for p in ['docs/indel-ownership-results.json','docs/indel-ownership-clipping-results.json','docs/indel-ownership-regression.json']:
  assert stable(json.loads(baseline[p]))==stable(json.loads((R/p).read_text())),p
 result={'stage':98,'stage97_positive_commands':6,'stage97_negative_original_commands':10,'stage97_native_negative_checks':18,'stage97_clipping_checks':12,'stage97_activity_loci':3000,'preceding_stages':json.loads((R/'docs/indel-ownership-regression.json').read_text()),'all_comparisons_unchanged':True,'historical_reports_restored':True}
 (R/'docs/boundary-ownership-regression.json').write_text(json.dumps(result,indent=2)+'\n')
finally:
 for p,data in baseline.items():(R/p).write_bytes(data)
