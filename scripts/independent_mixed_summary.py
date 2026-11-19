#!/usr/bin/env python3
"""Explicit admitted/refused denominators and compatibility gate, never a completion percentage."""
import json,pathlib,collections
R=pathlib.Path(__file__).resolve().parents[1];p=R/'docs/independent-mixed-audit-results.json';r=json.loads(p.read_text())
expected={'norm_boundary_trans','low_coverage','partial_span','spanning_snp','leading_gap','duplicate_name','late_N'}
metrics={};cases=[];unexpected=[];mismatches=0
for item in r['profiles']:
 row={'case':item['case'],'read_count':item['read_count'],'comparisons':[]}
 for c in item['comparisons']:
  stats=metrics.setdefault(c['mode'],collections.Counter());stats['commands']+=1
  stats['admitted' if c['native_admitted'] else 'refused']+=1
  if not c['native_admitted'] and item['case'] not in expected:unexpected.append({'case':item['case'],'mode':c['mode']})
  if c['native_admitted']:
   for rec in c['all_fields']['records']:
    stats['record_comparisons']+=1
    for f in ['CHROM','POS','REF','ALT','FORMAT/GT','FORMAT/PL','FORMAT/GQ','FORMAT/AD']:
     v=rec['fields'].get(f);assert v is not None
     stats[f+':'+v['status']]+=1
     if v['status']!='equal':mismatches+=1
  row['comparisons'].append({'mode':c['mode'],'admitted':c['native_admitted'],'target_differences':c['target_differences']})
 cases.append(row)
gate=mismatches==0 and not unexpected and all(v['admitted']>0 for v in metrics.values())
r['unexpected_refusals']=unexpected;r['compatibility_gate_passed']=gate;p.write_text(json.dumps(r,indent=2)+'\n')
out={'stage':91,'public_opt_in_enabled':False,'compatibility_gate_passed':gate,'unexpected_refusals':unexpected,'admitted_mismatches':mismatches,'mode_metrics':metrics,'cases':cases,'scope':'independent test-only candidate flow; expected unsupported cases are reported separately and cannot turn total refusal into a passing gate'}
(R/'docs/independent-mixed-audit-summary.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps({k:v for k,v in out.items() if k!='cases'},indent=2))
