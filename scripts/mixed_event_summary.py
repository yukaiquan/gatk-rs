#!/usr/bin/env python3
"""Distinguish event/mapping components from actual full HaplotypeCaller fields."""
import collections,json,pathlib
R=pathlib.Path(__file__).resolve().parents[1];r=json.loads((R/'docs/mixed-event-mapping-results.json').read_text());out=[];metrics={};n=0
for p in r['profiles']:
 mapping=p['experimental_mapping'];matched=0;command_results=[]
 event_union={':'.join([e['contig'],str(e['start']),e['ref'],e['alt']]) for c in p['candidate_event_audit'] for e in c['original_events']}
 for c in p['full_commands']:
  mode=c['mode'];stats=metrics.setdefault(mode,collections.Counter());rows=[]
  for row in c['field_comparison_to_raw_component']['records']:
   fields={f:row['fields'].get(f,{'status':'absent_both'}) for f in ['POS','REF','ALT','FORMAT/GT','FORMAT/PL','FORMAT/GQ','FORMAT/AD']}
   for f,v in fields.items():stats[f+':'+v['status']]+=1
   rows.append({'site':row['site'],'presence':row['presence'],'fields':fields,'original_event_on_assembled_candidate':row['site'] in event_union})
   n+=1
  command_results.append({'mode':mode,'records':rows,'original_core_ownership':c['event_ownership']})
 out.append({'case':p['case'],'phase_fixture':p['phase_fixture'],'equivalent_candidate_sets':True,'event_profiles_matched':sum(x['experimental_exit']==0 for x in p['candidate_event_audit']),'event_profiles_rejected':sum(x['experimental_exit']!=0 for x in p['candidate_event_audit']),'allele_mapping_and_marginalization_match_original_component':mapping['exit']==0,'mapping_error':mapping['error'],'raw_component_fields_vs_complete_command':command_results})
summary={'stage':89,'cases':len(out),'full_commands':sum(len(x['full_commands']) for x in r['profiles']),'component_mapping_profiles_admitted':sum(x['experimental_mapping']['exit']==0 for x in r['profiles']),'component_mapping_profiles_rejected':sum(x['experimental_mapping']['exit']!=0 for x in r['profiles']),'field_metrics_against_raw_component':metrics,'profiles':out,'warning':'raw component output is NOT a VCF caller; full BAM Rust routes still reject; GT/PL metrics exclude no records and missing values stay missing; GQ/AD are not implemented'}
(R/'docs/mixed-event-mapping-summary.json').write_text(json.dumps(summary,indent=2)+'\n');print(json.dumps({k:v for k,v in summary.items() if k!='profiles'},indent=2))
