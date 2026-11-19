#!/usr/bin/env python3
"""Rerun and preserve milestone-93 reports, recording regression without volatile panic PIDs."""
import pathlib,json,subprocess,sys
R=pathlib.Path(__file__).resolve().parents[1];p=R/'docs/event-window-audit-results.json'
# Retained historical report is identical in local and published snapshot histories.
baseline=subprocess.check_output(['git','show','HEAD:docs/event-window-audit-results.json'],cwd=R)
assert sys.argv[1:] in ([],['--existing-run'])
try:
 if not sys.argv[1:]:subprocess.run([sys.executable,str(R/'scripts/event_window_audit.py')],cwd=R,check=True)
 old=json.loads(baseline);new=json.loads(p.read_text());assert new['compatibility_gate_passed'] and len(new['profiles'])==26
 checks=[]
 for a,b in zip(old['profiles'],new['profiles'],strict=True):
  assert a['case']==b['case'] and a['input_hashes']==b['input_hashes']
  for x,y in zip(a['comparisons'],b['comparisons'],strict=True):
   assert x==y,(a['case'],x['mode'])
  for model in ['CONSERVATIVE','NONE']:
   assert a['native'][model]['exit']==b['native'][model]['exit'] and a['native'][model]['records']==b['native'][model]['records']
  checks.append({'case':b['case'],'admitted':b['native']['NONE']['exit']==0,'both_configurations_and_all_fields_unchanged':True})
 (R/'docs/activity-attachment-prior26-results.json').write_text(json.dumps({'stage':94,'original_commands':52,'profiles':checks,'passed':True},indent=2)+'\n')
finally:p.write_bytes(baseline)
