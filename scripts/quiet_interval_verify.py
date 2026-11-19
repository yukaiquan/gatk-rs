#!/usr/bin/env python3
"""Verify the limited quiet-domain audit without promoting general interval calling."""
import pathlib,json,re,hashlib
R=pathlib.Path(__file__).resolve().parents[1]
def read(n):return json.loads((R/'docs'/n).read_text())
x=read('quiet-interval-results.json');b=read('quiet-interval-boundaries.json');r=read('quiet-interval-regression.json')
assert not x['public_command_enabled'] and r['all_comparisons_unchanged'] and r['historical_reports_restored']
assert len(x['profiles'])==48 and len(x['negative_checks'])==36
assert len(b['negative_checks'])==36 and len(b['original_interval_observations'])==8
for p in x['profiles']:
 assert p['target_fields_exact'] and p['native_active_trace_exact'] and len(p['cores'])==2 and len(p['records'])==2
 assert len({v['site'][1] for v in p['records']})==2
 assert all(set(v['fields'])=={'GT','PL','GQ','AD'} for v in p['records'])
 folder=R/'tests/work/quiet-interval'/p['case']/p['index']
 trace=folder/f"native-{p['configuration']}-{p['interval_mode']}-{p['index']}.tsv"
 rows=trace.read_text().splitlines();assert 'INDEX_AUDIT\t20\tfull_scan_equal' in rows
 positions=[int(v.split('\t')[1]) for v in rows if v.startswith('ACTIVITY\t')]
 if p['interval_mode']=='whole':assert positions==list(range(1,1001))
 else:
  domains=[v.split('\t') for v in rows if v.startswith('DOMAIN\t')];assert len(domains)==1
  a,z=map(int,domains[0][1:3]);assert positions==list(range(a,z+1)) and len(positions)<1000
assert all(n['no_output'] for n in x['negative_checks'])
assert all(n['no_output_or_trace'] for n in b['negative_checks'])
assert all('query disagrees with full scan' in n['reason'] for n in b['negative_checks'] if n['case']=='stale_append')
assert all(n['native_refused'] and n['no_output_or_trace'] for n in b['original_interval_observations'])
counts={}
for name in ['all-tests','examples']:
 s=(R/'tests/work'/f'quiet-interval-{name}.log').read_text();rows=re.findall(r'test result: (\w+)\. (\d+) passed; (\d+) failed; (\d+) ignored',s)
 assert rows and all(a=='ok' and c=='0' for a,b,c,d in rows)
 counts[name]={'passed':sum(int(b) for a,b,c,d in rows),'ignored':sum(int(d) for a,b,c,d in rows)}
s=(R/'tests/work/quiet-interval-clippy.log').read_text();assert 'Finished' in s and 'error:' not in s
source=read('quiet-interval-source.json')
for p in source['sources']+source['notice_hashes_rechecked']:
 path=R/p.get('local',p.get('path'));assert hashlib.sha256(path.read_bytes()).hexdigest()==p['sha256']
v=dict(stage=100,baseline='00a11fd85444ab39e4d9d2c6a7b46f788f72bb4e',quiet_contiguous_subgate_passed=True,general_interval_release_gate_passed=False,complete_original_equivalent_comparisons=48,native_equivalent_mode_checks=96,separate_original_interval_observations=8,native_refusal_checks=72,target_field_differences_in_admitted_cases=0,mandatory_scan_integrity_audit=True,no_speedup_claim=True,public_command_enabled=False,test_counts=counts,clippy_all_targets_warnings_denied=True,historical_regression=r)
artifacts=[]
for case in ['insertion','deletion','left_snp']:
 for kind in ['bai','csi']:
  folder=R/'tests/work/quiet-interval'/case/kind
  for name in ['reads.bam','reads.bam.'+kind,'ref.fa','ref.fa.fai','ref.dict']:
   path=folder/name;artifacts.append({'path':str(path.relative_to(R)),'sha256':hashlib.sha256(path.read_bytes()).hexdigest()})
v['synthetic_input_hashes']=artifacts
paths=sorted([*R.glob('scripts/quiet_interval*.py'),*R.glob('docs/quiet-interval*.json'),R/'tests/bam_ownership_audit.rs',R/'docs/QUIET-INTERVALS.md',R/'docs/CALLER-RELEASE-GATES.md',R/'NOTICE'])
v['sha256']={str(p.relative_to(R)):hashlib.sha256(p.read_bytes()).hexdigest() for p in paths if p.name!='quiet-interval-verification.json'}
(R/'docs/quiet-interval-verification.json').write_text(json.dumps(v,indent=2)+'\n');print('quiet contiguous subgate verified; general interval gate blocked',counts)
