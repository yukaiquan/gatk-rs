#!/usr/bin/env python3
"""Keep partial-interval observations separate from the whole-contig equivalence gate."""
import pathlib,json
R=pathlib.Path(__file__).resolve().parents[1]
x=json.loads((R/'docs/caller-index-results.json').read_text());assert x['all_gates_passed']
observations=[]
for p in x['partial_interval_original_observations']:
 b=next(v for v in x['profiles'] if v['case']=='insertion' and v['index']=='bai' and v['configuration']==p['configuration'] and v['interval_mode']=='whole')
 whole={tuple(v['site']):v['fields'] for v in b['records']};part={tuple(v['site']):v['fields'] for v in p['original_records']};diff=[]
 for site in sorted(whole.keys()|part.keys()):
  for field in ['GT','PL','GQ','AD']:
   a=whole.get(site,{}).get(field);z=part.get(site,{}).get(field)
   if a!=z:diff.append({'site':list(site),'field':field,'whole_original':a,'interval_original':z})
 observations.append({**p,'differences_from_whole':diff,'interpretation':'original-only observation; native explicitly refuses this partial interval'})
assert len(x['profiles'])==36 and all(p['all_target_fields_exact'] and p['native_trace_exact'] and p['unique_positions'] for p in x['profiles'])
result={'stage':99,'whole_contig_union_subgate_passed':True,'general_partitioned_interval_release_gate_passed':False,'no_speedup_claim':True,'complete_original_equivalent_comparisons':36,'partial_original_observations':observations,'index_negative_checks':len(x['negative_checks']),'public_command_enabled':False}
(R/'docs/caller-index-interval-evidence.json').write_text(json.dumps(result,indent=2)+'\n')
print('whole-contig subgate passed; general partial-interval gate remains blocked')
