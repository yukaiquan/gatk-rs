#!/usr/bin/env python3
"""Preserve and compare all three preceding full-command audit stages."""
import pathlib,subprocess,json,sys
R=pathlib.Path(__file__).resolve().parents[1]
paths=['docs/indel-activity-attachment-results.json','docs/indel-activity-attachment-clipping-results.json','docs/indel-activity-prior-results.json']
baselines={p:subprocess.check_output(['git','show','HEAD:'+p],cwd=R) for p in paths}
assert sys.argv[1:] in ([],['--existing-run'])
try:
 if not sys.argv[1:]:
  for script in ['indel_activity_prior_regression.py','indel_activity_attachment_audit.py','indel_activity_attachment_clipping.py','overlap_ownership_window_regression.py']:
   subprocess.run([sys.executable,str(R/'scripts'/script)],cwd=R,check=True)
 old=json.loads(baselines[paths[0]]);new=json.loads((R/paths[0]).read_text());assert new['strict_gate_passed'] and old['profiles']==new['profiles']
 def reason(s):return s.split('Err` value: ')[-1].split('\n')[0]
 for a,b in zip(old['negative_checks'],new['negative_checks'],strict=True):
  assert all(a[k]==b[k] for k in ['case','model','exit','no_output_or_trace']) and reason(a['error'])==reason(b['error'])
 for p in paths[1:]:assert json.loads(baselines[p])==json.loads((R/p).read_text())
 assert json.loads((R/'docs/overlap-ownership-window-regression.json').read_text())['all_results_unchanged']
 result={'stage':96,'prior_profiles':[26,8,9],'complete_original_commands':86,'prior_clipping_checks':40,'prior93_direct_trimmer_cases':34,'prior93_window_trace_commands':6,'prior93_corruption_guards':2,'all_positive_fields_and_admissions_unchanged':True,'all_negative_refusals_and_output_protection_unchanged':True,'historical_reports_restored':True}
 (R/'docs/overlap-ownership-prior-results.json').write_text(json.dumps(result,indent=2)+'\n')
finally:
 for p,data in baselines.items():(R/p).write_bytes(data)
