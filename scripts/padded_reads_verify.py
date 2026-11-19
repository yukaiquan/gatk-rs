#!/usr/bin/env python3
"""Verify the explicit bounded padded-evidence audit; do not promote general calling."""
import pathlib,json,re,hashlib
R=pathlib.Path(__file__).resolve().parents[1]
def read(n):return json.loads((R/'docs'/n).read_text())
x=read('padded-reads-results.json');b=read('padded-reads-boundaries.json');r=read('padded-reads-regression.json')
assert len(x['profiles'])==28 and not x['public_command_enabled']
assert len(b['negative_checks'])==50 and all(n['no_output_or_trace'] for n in b['negative_checks'])
assert r['all_comparisons_unchanged'] and r['historical_reports_restored']
for n in b['negative_checks']:
 if n['case']=='stale_external_append':assert 'query disagrees with full scan' in n['reason']
 if n['case']=='repeat_shift':assert n['reason']=='"normalization changes or obscures active-core ownership"'
for p in x['profiles']:
 assert p['target_fields_exact'] and p['scan_index_trace_exact'] and len(p['cores'])==2 and len(p['records'])==2
 assert all(set(v['fields'])=={'GT','PL','GQ','AD'} and 385<=int(v['site'][1])<=736 for v in p['records'])
 assert len({v['site'][1] for v in p['records']})==2
 assert all(d['candidates_exact'] and d['prepared_reads_exact'] and d['component_attachment_exact'] and d['original_attached_names_exact'] for d in p['details'])
 attached={name for d in p['details'] for name in d['attached_names']};select=p['selection']
 if p['case']=='padded_only':
  assert {'left_external','right_external'}<=attached
  assert {'left_external','right_external'}<={v[2] for v in select if v[0]=='OUTSIDE'}
 if p['case']=='unrelated':
  assert {'far_left','far_right'}=={v[1] for v in select if v[0]=='EXCLUDE'}
  assert not {'far_left','far_right'}&attached
 if p['case']=='shard_unused':
  assert {'shard_left','shard_right'}=={v[1] for v in select if v[0]=='SELECT' and v[2]=='no_active_padding'}
  assert not {'shard_left','shard_right'}&attached
 folder=R/'tests/work/padded-reads'/p['case']/p['index']
 rows=(folder/f"native-{p['configuration']}-{p['index']}.tsv").read_text().splitlines()
 assert 'EVIDENCE_DOMAIN\t285\t836' in rows
 assert [int(v.split('\t')[1]) for v in rows if v.startswith('ACTIVITY\t')]==list(range(385,737))
 expected=21 if p['case']=='flagged_duplicate' else 20 if p['case'] in ['left_cross','right_cross','both_cross','unrelated'] else 22
 assert f'INDEX_AUDIT\t{expected}\tfull_scan_equal' in rows
counts={}
for name in ['all-tests','examples']:
 s=(R/'tests/work'/f'padded-reads-{name}.log').read_text();rows=re.findall(r'test result: (\w+)\. (\d+) passed; (\d+) failed; (\d+) ignored',s)
 assert rows and all(a=='ok' and c=='0' for a,b,c,d in rows)
 counts[name]={'passed':sum(int(b) for a,b,c,d in rows),'ignored':sum(int(d) for a,b,c,d in rows)}
s=(R/'tests/work/padded-reads-clippy.log').read_text();assert 'Finished' in s and 'error:' not in s
source=read('padded-reads-source.json')
for p in source['sources']+source['notice_hashes_rechecked']:
 assert hashlib.sha256((R/p.get('local',p.get('path'))).read_bytes()).hexdigest()==p['sha256']
v=dict(stage=101,baseline='53120579b0bf653d31265f24fb41412e51e7d4d4',bounded_external_padded_evidence_subgate_passed=True,general_interval_release_gate_passed=False,complete_original_comparisons=28,native_mode_checks=56,native_refusals=50,stock_original_region_attachments_compared=True,clipping_coordinates_and_CIGAR_compared_using_original_methods=True,target_field_differences=0,mandatory_scan_audit=True,no_speedup_claim=True,public_command_enabled=False,test_counts=counts,historical_regression=r)
v['historical_assertion_recheck']=json.loads((R/'tests/work/padded-reads-historical-assertion.json').read_text())
assert v['historical_assertion_recheck']=={'exact_error_assertion':True,'historical_report_byte_identical':True}
v['synthetic_input_hashes']=[]
for case in sorted({p['case'] for p in x['profiles']}):
 for kind in ['bai','csi']:
  folder=R/'tests/work/padded-reads'/case/kind
  for name in ['reads.bam','reads.bam.'+kind,'ref.fa','ref.fa.fai','ref.dict']:
   path=folder/name;v['synthetic_input_hashes'].append(dict(path=str(path.relative_to(R)),sha256=hashlib.sha256(path.read_bytes()).hexdigest()))
paths=sorted([*R.glob('scripts/padded_reads*.py'),*R.glob('docs/padded-reads*.json'),R/'tests/bam_ownership_audit.rs',R/'scripts/quiet_interval_boundaries.py',R/'docs/PADDED-READS.md',R/'docs/CALLER-RELEASE-GATES.md',R/'NOTICE'])
v['sha256']={str(p.relative_to(R)):hashlib.sha256(p.read_bytes()).hexdigest() for p in paths if p.name!='padded-reads-verification.json'}
(R/'docs/padded-reads-verification.json').write_text(json.dumps(v,indent=2)+'\n');print('bounded padded evidence verified; general interval gate remains blocked',counts)
