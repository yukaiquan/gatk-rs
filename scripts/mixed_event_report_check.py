#!/usr/bin/env python3
"""Cross-check actual full HC calls against independently assembled candidate event evidence."""
import json,pathlib
R=pathlib.Path(__file__).resolve().parents[1];r=json.loads((R/'docs/mixed-event-acceptance-results.json').read_text());summary=[];total=0
for p in r['profiles']:
 union={f"{e['contig']}:{e['start']}:{e['ref']}:{e['alt']}" for c in p['candidate_event_audit'] for e in c['original_events']}
 complex_events=[e for c in p['candidate_event_audit'] for e in c['original_events'] if len(e['ref'])!=len(e['alt']) and e['ref'][0]!=e['alt'][0]]
 # Fixture edit overlap need not survive original alignment/normalization. Report it, never assume it.
 normalized_overlap=any(not c['disjoint_reference_spans'] for c in p['candidate_event_audit'])
 calls=[]
 for cmd in p['full_commands']:
  for rec in cmd['field_comparison_to_refused_Rust']['records']:
   assert rec['site'] in union,(p['case'],rec['site'],union)
   assert rec['presence']=='gatk_only' and all(v['rust'] is None for v in rec['fields'].values())
   total+=1;calls.append({'mode':cmd['mode'],'site':rec['site']})
  assert all(o['reference_span_within_core'] for o in cmd['event_ownership'])
 assert all(x['no_partial_stdout'] for x in p['rust_refusals'])
 summary.append({'case':p['case'],'original_calls_supported_by_assembled_candidate_events':calls,'complex_anchor_events':complex_events,'fixture_edit_overlap':p['overlap_fixture'],'normalized_reference_span_overlap':normalized_overlap})
out={'stage':88,'full_original_records_checked':total,'no_Rust_VCF_emitted':True,'reference_spans_within_original_active_cores':True,'cross_checks':summary,'interpretation':'candidate/event evidence supports original calls; does not provide Rust genotype/VCF compatibility'}
(R/'docs/mixed-event-cross-check.json').write_text(json.dumps(out,indent=2)+'\n');print(total,'full original records trace to assembled candidate events; Rust remains refused')
