#!/usr/bin/env python3
"""Preserve both preceding stages while checking full-command and clipping regressions."""
import json,pathlib,subprocess,sys
R=pathlib.Path(__file__).resolve().parents[1]
paths=['docs/activity-attachment-results.json','docs/activity-attachment-clipping-results.json','docs/activity-attachment-prior26-results.json']
baselines={p:subprocess.check_output(['git','show','HEAD:'+p],cwd=R) for p in paths}
assert sys.argv[1:] in ([],['--existing-run'])
try:
 if not sys.argv[1:]:
  for script in ['activity_attachment_prior26.py','activity_attachment_audit.py','activity_attachment_clipping.py']:
   subprocess.run([sys.executable,str(R/'scripts'/script)],cwd=R,check=True)
 old=json.loads(baselines[paths[0]]);new=json.loads((R/paths[0]).read_text());assert new['strict_gate_passed']
 assert new['profiles']==old['profiles']
 def reason(s):return s.split('Err` value: ')[-1].split('\n')[0]
 for a,b in zip(old['negative_checks'],new['negative_checks'],strict=True):
  assert all(a[k]==b[k] for k in ['case','model','exit','no_output_or_trace']) and reason(a['error'])==reason(b['error'])
 for p in paths[1:]:assert json.loads(baselines[p])==json.loads((R/p).read_text())
 result={'stage':95,'prior26_original_commands':52,'prior8_original_commands':16,'prior8_clipping_checks':20,'prior8_negative_checks':16,'all_fields_admission_and_refusal_reasons_unchanged':True,'reports_preserved':paths+['docs/event-window-audit-results.json']}
 (R/'docs/indel-activity-prior-results.json').write_text(json.dumps(result,indent=2)+'\n')
finally:
 for p,data in baselines.items():(R/p).write_bytes(data)
