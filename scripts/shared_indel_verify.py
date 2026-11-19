#!/usr/bin/env python3
"""Verify the bounded fallback and keep the user-entry decision blocked."""
import pathlib,json,re,hashlib
R=pathlib.Path(__file__).resolve().parents[1]
def read(n):return json.loads((R/'docs'/n).read_text())
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
x=read('shared-indel-results.json');b=read('shared-indel-boundaries.json');e=read('shared-indel-evidence.json');g=read('shared-indel-options.json');entry=read('caller-entry-gate-audit.json')
assert len(x['profiles'])==48 and not x['public_command_enabled']
assert len(b['negative_checks'])==62 and len(b['original_observations'])==12
assert len(e['checks'])==16 and len(g['checks'])==24
errors={'two_domain_events':'exactly one one-base internal indel','two_shared_loci':'one shared event locus','outside_boundary':'shared indel intersects foreign active padding','repeat_shift':'shared indel normalization changes event coordinates','longer_gap':'exactly one one-base internal indel','omit_shared':'query disagrees with full scan','duplicate_name':'duplicate read name','late_partial':'short or partial-site evidence'}
for v in b['negative_checks']:
 assert v['no_output_or_trace']
 if v['case'] in errors:assert errors[v['case']] in v['reason'],v
for v in b['original_observations']:
 assert v['native_refused'] and v['no_output_or_trace']
 if v['case']=='omit_shared':assert len(v['original_records'])==2 and all(p['fields']['AD']=='11,10' for p in v['original_records'])
assert {v['setting'] for v in g['checks']}=={'absent','missing_parent','missing_clip','conflicting_snp'}
for v in g['checks']:
 assert v['no_output_or_trace']
 assert ('nonreference shared evidence' if v['setting']=='absent' else 'shared indel audit requires shared domains') in v['reason']
for v in e['checks']:
 assert v['joint_separate_regional_evidence_exact'] and v['joint_separate_target_fields_exact']
 rows=v['shared_read_clipping'];assert len(rows)==4
 assert sum(r['indel_retained'] for r in rows)==sum(r['foreign_indel_clipped_before_assembly'] for r in rows)==2
folders=set()
for p in x['profiles']:
 assert p['target_fields_exact'] and p['scan_index_trace_exact']
 mode=p['interval_mode'];domains=([(350,505),(600,751)] if mode=='joint' else [(350,505)] if mode=='left' else [(600,751)])
 assert len(p['cores'])==len(p['records'])==len(domains)
 positions=[int(v['site'][1]) for v in p['records']];assert positions==sorted(set(positions))
 site=p['shared_site']
 for v in p['records']:
  assert set(v['fields'])=={'GT','PL','GQ','AD'} and any(a<=int(v['site'][1])<=z for a,z in domains)
  assert v['fields']['AD']==('11,11' if int(v['site'][1])==site else '12,10')
  if int(v['site'][1])==site:assert abs(len(v['site'][2])-len(v['site'][3]))==1
 for d in p['details']:
  assert all(d[k] for k in ['candidates_exact','prepared_reads_exact','component_attachment_exact','original_attached_names_exact'])
  assert len(d['attached_names'])==22 and all(d['attached_names'].count('shared'+str(j))==1 for j in range(2))
 folder=R/'tests/work/shared-indel'/p['case']/p['index'];folders.add((folder,p['index']))
 f=folder/f"native-{p['configuration']}-{mode}-{p['index']}.tsv";rows=f.read_text().splitlines()
 assert [int(v.split('\t')[1]) for v in rows if v.startswith('ACTIVITY\t')]==[v for a,z in domains for v in range(a,z+1)]
 assert [tuple(map(int,v.split('\t')[1:3])) for v in rows if v.startswith('DOMAIN\t')]==domains
 assert f'INDEX_AUDIT\t{20*len(domains)+2}\tfull_scan_equal' in rows
 assert [int(v.split('\t')[1]) for v in f.with_suffix('.vcf').read_text().splitlines() if not v.startswith('#')]==positions
assert entry['promotion_decision']=='blocked' and not entry['public_command_enabled'] and entry['probe_artifacts_cleaned']
assert entry['gate5_observation']['exit']!=0 and entry['gate5_observation']['partial_trace_left']
for p,h in entry['sha256'].items():assert sha(R/p)==h
assert not (R/'tests/work/caller-entry-gates/owned-partial-trace.tsv').exists()
counts={}
for name in ['all-tests','examples']:
 s=(R/'tests/work'/f'shared-indel-{name}.log').read_text();rows=re.findall(r'test result: (\w+)\. (\d+) passed; (\d+) failed; (\d+) ignored',s)
 assert rows and all(a=='ok' and c=='0' for a,b,c,d in rows)
 counts[name]={'passed':sum(int(b) for a,b,c,d in rows),'ignored':sum(int(d) for a,b,c,d in rows)}
assert counts=={'all-tests':{'passed':198,'ignored':5},'examples':{'passed':65,'ignored':0}},counts
s=(R/'tests/work/shared-indel-clippy.log').read_text();assert 'Finished' in s and 'error:' not in s
source=read('shared-indel-source.json')
for p in source['sources']+source['notice_hashes_rechecked']:assert sha(R/p.get('local',p.get('path')))==p['sha256']
r=read('shared-indel-regression.json');assert r['all_comparisons_unchanged'] and r['historical_reports_restored']
v=dict(stage=105,baseline='4a39f96c7d7e2c5a5265a2849c38df89e897cb96',bounded_shared_one_base_indel_subgate_passed=True,experimental_entry_gate_passed=False,known_output_io_atomicity_blocker=True,general_interval_release_gate_passed=False,complete_original_comparisons=48,native_mode_checks=96,input_integrity_refusals=62,option_guard_refusals=24,separate_original_boundary_observations=12,target_field_differences_in_admitted_cases=0,pre_assembly_clipping_verified=True,joint_separate_regional_evidence_compared=True,mandatory_full_scan_audit=True,no_speedup_claim=True,public_command_enabled=False,test_counts=counts,historical_regression=r)
v['synthetic_input_hashes']=[]
for folder,kind in sorted(folders):
 for name in ['reads.bam','reads.bam.'+kind,'ref.fa','ref.fa.fai','ref.dict']:
  path=folder/name;v['synthetic_input_hashes'].append(dict(path=str(path.relative_to(R)),sha256=sha(path)))
paths=sorted([*R.glob('scripts/shared_indel*.py'),*R.glob('docs/shared-indel*.json'),R/'scripts/caller_entry_gate_audit.py',R/'docs/caller-entry-gate-audit.json',R/'tests/bam_ownership_audit.rs',R/'docs/SHARED-INDEL.md',R/'docs/EXPERIMENTAL-CALLER-MILESTONE.md',R/'docs/CALLER-RELEASE-GATES.md',R/'NOTICE'])
v['sha256']={str(p.relative_to(R)):sha(p) for p in paths if p.name!='shared-indel-verification.json'}
(R/'docs/shared-indel-verification.json').write_text(json.dumps(v,indent=2)+'\n');print('bounded shared-indel fallback verified; user entry and I/O atomicity gates remain blocked',counts)
