#!/usr/bin/env python3
"""Validate diagnostic evidence without rerunning the matrix or changing admission."""
import pathlib,json,subprocess,hashlib
R=pathlib.Path(__file__).resolve().parents[1];BASE='1c3d4fe4e7814409715e42e1153f27f74d72abb6'
a=json.loads((R/'docs/low-quality-stages.json').read_text());b=json.loads((R/'docs/low-quality-pipeline.json').read_text())
assert a['default_min_bq']==10 and len(a['activity'])==12 and len(a['pairhmm'])==6
for x in a['activity']:
 assert x['original'][:2]==x['rust'][:2] and x['original'][1]==str(int(x['q']>x['threshold']))
 assert x['max_likelihood_difference']<=1e-10
for x in a['pairhmm']:
 assert x['capped_arrays_exact'] and x['likelihood_difference']==0
 assert int(x['original'][0].split(',')[8])==(6 if x['q']<18 else x['q'])
rows={x['case']:x['original_observation'] for x in a['tail_and_assembly']}
assert rows['left-Q9'][1:4]==['16','5H59M','59'] and rows['right-Q9'][2]=='59M5H'
assert rows['internal-Q9'][4]=='0:28,33:64' and rows['internal-Q10'][4]=='0:64'
assert rows['internal-N'][4]=='0:28,33:64'
assert rows['length-14'][4]=='' and rows['length-15'][4:6]==['0:15','-1']
assert rows['length-16'][5]=='0' and rows['last-only-start'][5]=='-1'
assert int(rows['last-extension'][6])==int(rows['length-16'][6])+1
assert len(b['checks'])==36
summary={}
for threshold in [18,10]:
 cases=[(c,next(x for x in c['temporary_candidates'] if x['activity_threshold']==threshold)) for c in b['checks']]
 summary[str(threshold)]={'equal_VCF_records':sum(x['exit']==0 and x['records']==c['original_records'] for c,x in cases),'refused':sum(x['exit']!=0 for c,x in cases),'successful_but_different':sum(x['exit']==0 and x['records']!=c['original_records'] for c,x in cases)}
for c in b['checks']:
 assert c['mapq']==60 and c['production_refused'] and len(c['temporary_candidates'])==2
 if c['quality_profile']=='site10':
  v=c['temporary_candidates'];assert v[0]['diagnostic']==v[1]['diagnostic'] and all(x['exit']==2 for x in v)
  if c['case']=='snp':assert c['original_records']==[] and 'STAGE_ACTIVITY []' in v[0]['diagnostic']
  else:
   assert c['original_records'][0][1]=='550' and len(c['original_records'])==1
   assert '(508, 593, true)' in v[0]['diagnostic'] and 'STAGE_EVENT 500 500' in v[0]['diagnostic']
subprocess.run(['git','diff','--exit-code',BASE,'--','src','examples','Cargo.lock','Cargo.toml'],cwd=R,check=True)
files=['docs/low-quality-stages.json','docs/low-quality-pipeline.json','scripts/low_quality_stages.py','scripts/low_quality_pipeline.py','tests/oracles/LowQualityStagesProbe.java','tests/oracles/LowQualityActivityProbe.java']
result=dict(stage=116,baseline_tree=BASE,production_source_and_admission_unchanged=True,production_refusals=36,candidate_runs=72,original_commands=36,counterfactual_summary=summary,full_historical_regression_rerun=False,sha256={p:hashlib.sha256((R/p).read_bytes()).hexdigest() for p in files})
(R/'docs/low-quality-verification.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps(summary))
