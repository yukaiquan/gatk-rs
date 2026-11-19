#!/usr/bin/env python3
"""Verify only the bounded disconnected-domain subgate and its explicit counterexamples."""
import pathlib,json,re,hashlib
R=pathlib.Path(__file__).resolve().parents[1]
def read(n):return json.loads((R/'docs'/n).read_text())
x=read('disconnected-results.json');b=read('disconnected-boundaries.json');r=read('disconnected-regression.json')
assert len(x['profiles'])==56 and len(x['relationships'])==12 and len(x['original_whole_observations'])==4 and not x['public_command_enabled']
assert r['all_comparisons_unchanged'] and r['historical_reports_restored']
assert len(b['negative_checks'])==60 and len(b['original_observations'])==6
assert all(v['no_output_or_trace'] for v in b['negative_checks'])
for v in b['negative_checks']:
 if v['case']=='stale_second_domain':assert 'query disagrees with full scan' in v['reason']
 if v['case']=='second_partial':assert 'short or partial-site evidence unsupported' in v['reason']
 if v['case']=='invalid_position':assert 'unsupported primary evidence' in v['reason']
for p in x['profiles']:
 assert p['target_fields_exact'] and p['scan_index_trace_exact']
 mode=p['interval_mode'];expected_domains=([(101,350),(651,900)] if mode in ['joint','reverse_duplicate'] else [(101,350)] if mode=='left' else [(651,900)] if mode=='right' else [(1,1000)])
 count=1 if mode in ['left','right'] else 2
 assert len(p['cores'])==len(p['records'])==count
 assert all(set(v['fields'])=={'GT','PL','GQ','AD'} and any(a<=int(v['site'][1])<=z for a,z in expected_domains) for v in p['records'])
 assert len({v['site'][1] for v in p['records']})==count
 assert all(d['candidates_exact'] and d['prepared_reads_exact'] and d['component_attachment_exact'] and d['original_attached_names_exact'] for d in p['details'])
 folder=R/'tests/work/disconnected'/p['case']/p['index']
 trace=folder/f"native-{p['configuration']}-{mode}-{p['index']}.tsv";rows=trace.read_text().splitlines()
 assert [int(v.split('\t')[1]) for v in rows if v.startswith('ACTIVITY\t')]==[i for a,z in expected_domains for i in range(a,z+1)]
 if mode!='whole':assert [tuple(map(int,v.split('\t')[1:3])) for v in rows if v.startswith('DOMAIN\t')]==expected_domains
 assert f'INDEX_AUDIT\t{20*count}\tfull_scan_equal' in rows
 positions=[int(v.split('\t')[1]) for v in trace.with_suffix('.vcf').read_text().splitlines() if not v.startswith('#')]
 assert positions==sorted(set(positions))
 if p['case']=='unrequested_snp':
  excluded={v[1] for v in p['selection'] if v[0]=='EXCLUDE'}
  assert {f'gap_{a}_{j}' for a in range(2) for j in range(10)}<=excluded
for v in x['relationships']:
 assert v['joint_equals_separate_union'] and v['reverse_duplicate_exact']
 assert v['whole_equivalent']==(v['case']!='unrequested_snp')
for v in x['original_whole_observations']:
 assert len(v['original_whole_records'])==3 and any(p['site'][1]=='500' for p in v['original_whole_records'])
 assert v['native_whole_refused'] and v['no_output_or_trace']
for v in b['original_observations']:
 assert v['native_refused'] and v['no_output_or_trace']
 expected={'750'} if v['case']=='candidate_break' else {'251','750'}
 assert {p['site'][1] for p in v['original_records']}==expected
counts={}
for name in ['all-tests','examples']:
 s=(R/'tests/work'/f'disconnected-{name}.log').read_text();rows=re.findall(r'test result: (\w+)\. (\d+) passed; (\d+) failed; (\d+) ignored',s)
 assert rows and all(a=='ok' and c=='0' for a,b,c,d in rows)
 counts[name]={'passed':sum(int(b) for a,b,c,d in rows),'ignored':sum(int(d) for a,b,c,d in rows)}
s=(R/'tests/work/disconnected-clippy.log').read_text();assert 'Finished' in s and 'error:' not in s
source=read('disconnected-source.json')
for p in source['sources']+source['notice_hashes_rechecked']:
 assert hashlib.sha256((R/p.get('local',p.get('path'))).read_bytes()).hexdigest()==p['sha256']
v=dict(stage=102,baseline='bd9ccae19c82c1b453946209a7dc6252faabf73c',bounded_disconnected_subgate_passed=True,general_interval_release_gate_passed=False,complete_original_comparisons=56,native_mode_checks=112,native_refusals=60,non_equivalent_original_whole_observations=4,separate_original_boundary_observations=6,target_field_differences_in_admitted_cases=0,stock_original_attachments_compared=True,mandatory_full_scan_audit=True,no_speedup_claim=True,public_command_enabled=False,test_counts=counts,historical_regression=r)
v['synthetic_input_hashes']=[]
for case in sorted({p['case'] for p in x['profiles']}):
 for kind in ['bai','csi']:
  folder=R/'tests/work/disconnected'/case/kind
  for name in ['reads.bam','reads.bam.'+kind,'ref.fa','ref.fa.fai','ref.dict']:
   path=folder/name;v['synthetic_input_hashes'].append(dict(path=str(path.relative_to(R)),sha256=hashlib.sha256(path.read_bytes()).hexdigest()))
paths=sorted([*R.glob('scripts/disconnected*.py'),*R.glob('docs/disconnected*.json'),R/'tests/bam_ownership_audit.rs',R/'docs/DISCONNECTED-INTERVALS.md',R/'docs/CALLER-RELEASE-GATES.md',R/'NOTICE'])
v['sha256']={str(p.relative_to(R)):hashlib.sha256(p.read_bytes()).hexdigest() for p in paths if p.name!='disconnected-verification.json'}
(R/'docs/disconnected-verification.json').write_text(json.dumps(v,indent=2)+'\n');print('bounded disconnected subgate verified; general interval gate remains blocked',counts)
