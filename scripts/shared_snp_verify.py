#!/usr/bin/env python3
"""Verify one shared-SNP subgate without claiming general interval/caller compatibility."""
import pathlib,json,re,hashlib
R=pathlib.Path(__file__).resolve().parents[1]
def read(n):return json.loads((R/'docs'/n).read_text())
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
x=read('shared-snp-results.json');b=read('shared-snp-boundaries.json');e=read('shared-snp-evidence.json');g=read('shared-snp-options.json');z=read('shared-snp-inactive.json')
assert len(x['profiles'])==36 and not x['public_command_enabled']
assert len(b['negative_checks'])==56 and len(b['original_observations'])==12
assert len(e['checks'])==12 and len(g['checks'])==12
assert len(z['profiles'])==8 and len(z['empty_domain_observations'])==4
errors={'two_domain_events':'exactly one SNP per shared or external read','two_shared_loci':'one shared event locus','outside_boundary':'shared SNP intersects foreign active padding','repeat_shift':'normalization changes or obscures active-core ownership','omit_shared':'query disagrees with full scan','duplicate_name':'duplicate read name','late_partial':'short or partial-site evidence'}
for v in b['negative_checks']:
 assert v['no_output_or_trace']
 if v['case'] in errors:assert errors[v['case']] in v['reason']
for v in b['original_observations']:
 assert v['native_refused'] and v['no_output_or_trace']
 if v['case']=='omit_shared':assert len(v['original_records'])==2 and all(p['fields']['AD']=='11,10' for p in v['original_records'])
for v in g['checks']:
 assert v['no_output_or_trace']
 assert ('nonreference shared evidence' if v['setting']=='absent' else 'shared SNP audit requires shared-domain option') in v['reason']
for v in z['empty_domain_observations']:
 assert not v['original_records'] and v['original_pairhmm_rows']==0 and all(float(r[-1])==-1 for r in v['original_regions'])
 assert len(v['native_empty_region_refusals'])==2
 assert all(r['no_output_or_trace'] and 'require one or two active regions' in r['reason'] for r in v['native_empty_region_refusals'])
for v in e['checks']:
 assert v['joint_separate_regional_evidence_exact'] and v['joint_separate_target_fields_exact']
 rows=v['shared_read_clipping'];assert len(rows)==4
 assert sum(r['snp_retained'] for r in rows)==sum(r['foreign_snp_clipped_before_assembly'] for r in rows)==2
folders=set()
for p in x['profiles']+z['profiles']:
 assert p['target_fields_exact'] and p['scan_index_trace_exact']
 single=p['case']=='one_event';mode=p['interval_mode'];domains=([(350,501),(600,751)] if mode=='joint' else [(350,501)] if mode=='left' else [(600,751)])
 expected=1 if single or mode!='joint' else 2
 assert len(p['cores'])==len(p['records'])==expected
 positions=[int(v['site'][1]) for v in p['records']];assert positions==sorted(set(positions))
 site=450 if single else p['shared_site']
 for v in p['records']:
  assert set(v['fields'])=={'GT','PL','GQ','AD'} and any(a<=int(v['site'][1])<=z for a,z in domains)
  assert v['fields']['AD']==('11,11' if int(v['site'][1])==site else '12,10')
 for d in p['details']:
  assert all(d[k] for k in ['candidates_exact','prepared_reads_exact','component_attachment_exact','original_attached_names_exact'])
  assert len(d['attached_names'])==22 and all(d['attached_names'].count('shared'+str(j))==1 for j in range(2))
 folder=R/'tests/work'/('shared-snp-inactive' if single else 'shared-snp')/p['case']/p['index'];folders.add((folder,p['index']))
 f=folder/f"native-{p['configuration']}-{mode}-{p['index']}.tsv";rows=f.read_text().splitlines()
 assert [int(v.split('\t')[1]) for v in rows if v.startswith('ACTIVITY\t')]==[v for a,z in domains for v in range(a,z+1)]
 assert [tuple(map(int,v.split('\t')[1:3])) for v in rows if v.startswith('DOMAIN\t')]==domains
 assert f'INDEX_AUDIT\t{20*len(domains)+2}\tfull_scan_equal' in rows
 assert [int(v.split('\t')[1]) for v in f.with_suffix('.vcf').read_text().splitlines() if not v.startswith('#')]==positions
counts={}
for name in ['all-tests','examples']:
 s=(R/'tests/work'/f'shared-snp-{name}.log').read_text();rows=re.findall(r'test result: (\w+)\. (\d+) passed; (\d+) failed; (\d+) ignored',s)
 assert rows and all(a=='ok' and c=='0' for a,b,c,d in rows)
 counts[name]={'passed':sum(int(b) for a,b,c,d in rows),'ignored':sum(int(d) for a,b,c,d in rows)}
assert counts=={'all-tests':{'passed':198,'ignored':5},'examples':{'passed':65,'ignored':0}},counts
s=(R/'tests/work/shared-snp-clippy.log').read_text();assert 'Finished' in s and 'error:' not in s
source=read('shared-snp-source.json')
for p in source['sources']+source['notice_hashes_rechecked']:assert sha(R/p.get('local',p.get('path')))==p['sha256']
r=read('shared-snp-regression.json');assert r['all_comparisons_unchanged'] and r['historical_reports_restored']
v=dict(stage=104,baseline='a3b4cd4699910b48290e47975b25224d4b50a766',bounded_shared_snp_subgate_passed=True,general_interval_release_gate_passed=False,complete_original_comparisons=44,native_mode_checks=88,boundary_refusals=56,option_guard_refusals=12,empty_domain_refusals=8,separate_original_boundary_observations=12,separate_original_inactive_observations=4,target_field_differences_in_admitted_cases=0,stock_original_attachments_compared=True,pre_assembly_clipping_verified=True,joint_separate_regional_evidence_compared=True,mandatory_full_scan_audit=True,no_speedup_claim=True,public_command_enabled=False,test_counts=counts,historical_regression=r)
v['synthetic_input_hashes']=[]
for folder,kind in sorted(folders):
 for name in ['reads.bam','reads.bam.'+kind,'ref.fa','ref.fa.fai','ref.dict']:
  path=folder/name;v['synthetic_input_hashes'].append(dict(path=str(path.relative_to(R)),sha256=sha(path)))
paths=sorted([*R.glob('scripts/shared_snp*.py'),*R.glob('docs/shared-snp*.json'),R/'tests/bam_ownership_audit.rs',R/'docs/SHARED-SNP.md',R/'docs/CALLER-RELEASE-GATES.md',R/'NOTICE'])
v['sha256']={str(p.relative_to(R)):sha(p) for p in paths if p.name!='shared-snp-verification.json'}
(R/'docs/shared-snp-verification.json').write_text(json.dumps(v,indent=2)+'\n');print('bounded shared-SNP gate verified; general interval gate remains blocked',counts)
