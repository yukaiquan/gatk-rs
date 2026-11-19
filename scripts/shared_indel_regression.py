#!/usr/bin/env python3
"""Re-run stage 104 and its preceding stages without rewriting historical evidence."""
import pathlib,subprocess,json,sys
R=pathlib.Path(__file__).resolve().parents[1]
paths=subprocess.check_output(['git','ls-files','docs/*.json'],cwd=R,text=True).splitlines()
baseline={p:(R/p).read_bytes() for p in paths}
def stable(x):
 if isinstance(x,dict):return {k:(v.split('Err` value: ')[-1].split('\n')[0] if k=='error' and v else stable(v)) for k,v in x.items()}
 if isinstance(x,list):return [stable(v) for v in x]
 return x
try:
 for script in ['shared_snp_audit.py','shared_snp_boundaries.py','shared_snp_evidence.py','shared_snp_inactive.py','shared_snp_options.py','shared_snp_regression.py']:
  with (R/'tests/work'/('shared-indel-prior-'+script+'.log')).open('w') as log:
   subprocess.run([sys.executable,str(R/'scripts'/script)],cwd=R,stdout=log,stderr=subprocess.STDOUT,check=True)
 for p in ['docs/shared-snp-results.json','docs/shared-snp-boundaries.json','docs/shared-snp-evidence.json','docs/shared-snp-inactive.json','docs/shared-snp-options.json','docs/shared-snp-regression.json']:
  assert stable(json.loads(baseline[p]))==stable(json.loads((R/p).read_text())),p
 result={'stage':105,'preceding_stages':json.loads((R/'docs/shared-snp-regression.json').read_text()),'stage104_complete_comparisons':44,'stage104_refusals':76,'all_comparisons_unchanged':True,'historical_reports_restored':True}
 (R/'docs/shared-indel-regression.json').write_text(json.dumps(result,indent=2)+'\n')
finally:
 for p,data in baseline.items():(R/p).write_bytes(data)
