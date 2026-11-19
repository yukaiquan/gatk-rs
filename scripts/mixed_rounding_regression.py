#!/usr/bin/env python3
"""Re-run 22 input profiles; preserve historical reports and record exact field regression."""
import pathlib,subprocess,json,hashlib,sys
R=pathlib.Path(__file__).resolve().parents[1];names=['docs/independent-mixed-audit-results.json','docs/independent-mixed-audit-summary.json'];original={n:subprocess.check_output(['git','show','HEAD:'+n],cwd=R) for n in names}
if sys.argv[1:]!=['--existing-run']:
 assert not sys.argv[1:]
 for script in ['independent_mixed_audit.py','independent_mixed_summary.py']:
  subprocess.run([sys.executable,R/'scripts'/script],cwd=R,check=True)
a=json.loads(original[names[0]]);b=json.loads((R/names[0]).read_text());assert len(a['profiles'])==len(b['profiles'])==22
profiles=[]
for x,y in zip(a['profiles'],b['profiles']):
 assert x['case']==y['case'] and x['input_hashes']==y['input_hashes']
 assert all(x['native'][model]['exit']==y['native'][model]['exit'] for model in ['NONE','CONSERVATIVE'])
 for u,v in zip(x['comparisons'],y['comparisons']):assert u['mode']==v['mode'] and u['all_fields']==v['all_fields'] and u['target_differences']==v['target_differences']
 profiles.append({'case':y['case'],'input_hashes':y['input_hashes'],'strict_all_field_regression':True,'original_commands':[c['command'] for c in y['comparisons']],'admitted':[c['native_admitted'] for c in y['comparisons']],'target_differences':[c['target_differences'] for c in y['comparisons']]})
summary=json.loads((R/names[1]).read_text());assert summary['admitted_mismatches']==2 and not summary['compatibility_gate_passed']
out={'stage':92,'regression_passed':True,'compatibility_gate_passed':False,'full_original_commands':44,'profiles':profiles,'mode_metrics':summary['mode_metrics'],'new_full_report_sha256':hashlib.sha256((R/names[0]).read_bytes()).hexdigest(),'scope':'strict previous-record regression; two PL failures remain blockers, never tolerance-waived'}
(R/'docs/mixed-rounding-regression-results.json').write_text(json.dumps(out,indent=2)+'\n')
for n,data in original.items():(R/n).write_bytes(data)
print('22 profiles / 44 original commands: exact record regression; compatibility still blocked by 2 PL values')
