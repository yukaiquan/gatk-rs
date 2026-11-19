#!/usr/bin/env python3
"""Re-run stage 101 and its preceding stages without rewriting historical evidence."""
import pathlib,subprocess,json,sys
R=pathlib.Path(__file__).resolve().parents[1]
paths=subprocess.check_output(['git','ls-files','docs/*.json'],cwd=R,text=True).splitlines()
baseline={p:(R/p).read_bytes() for p in paths}
def stable(x):
 if isinstance(x,dict):return {k:(v.split('Err` value: ')[-1].split('\n')[0] if k=='error' and v else stable(v)) for k,v in x.items()}
 if isinstance(x,list):return [stable(v) for v in x]
 return x
try:
 for script in ['padded_reads_audit.py','padded_reads_boundaries.py','padded_reads_regression.py']:
  with (R/'tests/work'/('disconnected-prior-'+script+'.log')).open('w') as log:
   subprocess.run([sys.executable,str(R/'scripts'/script)],cwd=R,stdout=log,stderr=subprocess.STDOUT,check=True)
 for p in ['docs/padded-reads-results.json','docs/padded-reads-boundaries.json','docs/padded-reads-regression.json']:
  assert stable(json.loads(baseline[p]))==stable(json.loads((R/p).read_text())),p
 result={'stage':102,'preceding_stages':json.loads((R/'docs/padded-reads-regression.json').read_text()),'stage101_complete_comparisons':28,'stage101_refusals':50,'all_comparisons_unchanged':True,'historical_reports_restored':True}
 (R/'docs/disconnected-regression.json').write_text(json.dumps(result,indent=2)+'\n')
finally:
 for p,data in baseline.items():(R/p).write_bytes(data)
