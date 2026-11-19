#!/usr/bin/env python3
"""Verify the reference-only shared evidence gate; no general caller release claim."""
import pathlib,json,re,hashlib
R=pathlib.Path(__file__).resolve().parents[1]
def read(n):return json.loads((R/'docs'/n).read_text())
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
x=read('shared-domains-results.json');b=read('shared-domains-boundaries.json');i=read('shared-domains-index-evidence.json')
assert len(x['profiles'])==44 and len(x['relationships'])==12 and len(x['physical_inventories'])==3 and not x['public_command_enabled']
assert len(b['negative_checks'])==50 and len(b['original_observations'])==10
expected_errors={'shared_alternate':'nonreference shared evidence','outside_boundary':'out-of-domain event','repeat_shift':'normalization changes or obscures active-core ownership','duplicate_name':'duplicate read name','late_partial':'short or partial-site evidence','omit_shared':'query disagrees with full scan'}
for v in b['negative_checks']:
 assert v['no_output_or_trace']
 if v['case'] in expected_errors:assert expected_errors[v['case']] in v['reason'],v
for v in b['original_observations']:
 assert v['native_refused'] and v['no_output_or_trace']
 if v['case']=='omit_shared':
  assert len(v['original_records'])==2
  assert all(p['fields']['AD']=='11,10' for p in v['original_records'])
for p in x['profiles']:
 assert p['target_fields_exact'] and p['scan_index_trace_exact']
 mode=p['interval_mode'];domains=([(350,501),(600,751)] if mode in ['joint','duplicate_union'] else [(350,501)] if mode=='left' else [(600,751)])
 n=p['shared_count'];count=len(domains)
 assert n==(1 if p['case']=='insert_one' else 2)
 assert len(p['cores'])==len(p['records'])==count
 positions=[int(v['site'][1]) for v in p['records']]
 assert positions==sorted(set(positions))
 for v in p['records']:
  assert set(v['fields'])=={'GT','PL','GQ','AD'} and any(a<=int(v['site'][1])<=z for a,z in domains)
  assert v['fields']['AD']==f'{10+n},10'
 for d in p['details']:
  assert all(d[k] for k in ['candidates_exact','prepared_reads_exact','component_attachment_exact','original_attached_names_exact'])
  assert len(d['attached_names'])==20+n
  assert all(d['attached_names'].count('shared'+str(j))==1 for j in range(n))
 folder=R/'tests/work/shared-domains'/p['case']/(p['index']+'-'+p['layout'])
 trace=folder/f"native-{p['configuration']}-{mode}-{p['index']}.tsv";rows=trace.read_text().splitlines()
 assert [int(v.split('\t')[1]) for v in rows if v.startswith('ACTIVITY\t')]==[a for start,end in domains for a in range(start,end+1)]
 assert [tuple(map(int,v.split('\t')[1:3])) for v in rows if v.startswith('DOMAIN\t')]==domains
 assert [tuple(map(int,v.split('\t')[1:3])) for v in rows if v.startswith('EVIDENCE_DOMAIN\t')]==[(a-100,z+100) for a,z in domains]
 assert f'INDEX_AUDIT\t{20*count+n}\tfull_scan_equal' in rows
 assert [int(v.split('\t')[1]) for v in trace.with_suffix('.vcf').read_text().splitlines() if not v.startswith('#')]==positions
for v in x['relationships']:assert v['joint_equals_separate_union']
for v in x['physical_inventories']:
 n=1 if v['case']=='insert_one' else 2;s=v['shared_records']
 assert v['physical_records']==40+n and len(s)==n and len({p['start'] for p in s})==n
 assert all(p['position']==s[0]['position'] and p['sequence']==s[0]['sequence'] and p['qualities']==s[0]['qualities'] for p in s)
assert len(i['checks'])==2 and {v['index'] for v in i['checks']}=={'bai','csi'}
for v in i['checks']:
 assert v['same_bam_bytes'] and v['raw_chunks_repeated']==2*v['raw_chunks_before']
 for p in v['records']:
  assert p['physical_start']>>16 != p['physical_end']>>16
  assert p['normal_chunk_coverage']>=1 and p['repeated_chunk_coverage']==2*p['normal_chunk_coverage']
  assert p['omitted_index_chunk_coverage']==(0 if p['name']=='shared1' else 1)
assert len(i['joint_separate_evidence'])==12 and all(v['joint_separate_attachment_and_candidate_evidence_exact'] for v in i['joint_separate_evidence'])
d=i['identical_records'];assert len(set(d['distinct_physical_offsets']))==2
assert d['identical_sam_fields'] and d['caller_explicitly_rejects_duplicate_names'] and d['not_silently_collapsed']
counts={}
for name in ['all-tests','examples']:
 s=(R/'tests/work'/f'shared-domains-{name}.log').read_text();rows=re.findall(r'test result: (\w+)\. (\d+) passed; (\d+) failed; (\d+) ignored',s)
 assert rows and all(a=='ok' and c=='0' for a,b,c,d in rows)
 counts[name]={'passed':sum(int(b) for a,b,c,d in rows),'ignored':sum(int(d) for a,b,c,d in rows)}
assert counts=={'all-tests':{'passed':198,'ignored':5},'examples':{'passed':65,'ignored':0}},counts
s=(R/'tests/work/shared-domains-clippy.log').read_text();assert 'Finished' in s and 'error:' not in s
source=read('shared-domains-source.json')
for p in source['sources']+source['notice_hashes_rechecked']:assert sha(R/p.get('local',p.get('path')))==p['sha256']
r=read('shared-domains-regression.json')
assert r['all_comparisons_unchanged'] and r['historical_reports_restored']
v=dict(stage=103,baseline='d77108ee7c88d394393bbd002ab2b78bf05b906f',bounded_shared_reference_subgate_passed=True,general_interval_release_gate_passed=False,complete_original_comparisons=44,native_mode_checks=88,native_refusals=50,separate_original_boundary_observations=10,target_field_differences_in_admitted_cases=0,stock_original_attachments_compared=True,physical_record_identity_checked=True,joint_separate_regional_evidence_compared=True,mandatory_full_scan_audit=True,no_speedup_claim=True,public_command_enabled=False,test_counts=counts,historical_regression=r)
v['synthetic_input_hashes']=[]
folders=sorted({R/'tests/work/shared-domains'/p['case']/(p['index']+'-'+p['layout']) for p in x['profiles']})
for folder in folders:
 kind=folder.name.split('-')[0]
 for name in ['reads.bam','reads.bam.'+kind,'ref.fa','ref.fa.fai','ref.dict']:
  path=folder/name;v['synthetic_input_hashes'].append(dict(path=str(path.relative_to(R)),sha256=sha(path)))
paths=sorted([*R.glob('scripts/shared_domains*.py'),*R.glob('docs/shared-domains*.json'),R/'tests/bam_ownership_audit.rs',R/'docs/SHARED-DOMAINS.md',R/'docs/CALLER-RELEASE-GATES.md',R/'NOTICE'])
v['sha256']={str(p.relative_to(R)):sha(p) for p in paths if p.name!='shared-domains-verification.json'}
(R/'docs/shared-domains-verification.json').write_text(json.dumps(v,indent=2)+'\n');print('bounded shared-reference gate verified; general interval gate remains blocked',counts)
