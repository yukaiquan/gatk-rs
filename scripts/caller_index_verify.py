#!/usr/bin/env python3
"""Finalize only the bounded combined-caller index subgate after historical regressions."""
import pathlib,json,re,hashlib
R=pathlib.Path(__file__).resolve().parents[1]
def read(n):return json.loads((R/'docs'/n).read_text())
x=read('caller-index-results.json');e=read('caller-index-interval-evidence.json');r=read('caller-index-regression.json')
assert x['all_gates_passed'] and not x['public_command_enabled']
assert e['whole_contig_union_subgate_passed'] and not e['general_partitioned_interval_release_gate_passed']
assert r['all_comparisons_unchanged'] and r['historical_reports_restored']
assert len(x['profiles'])==36 and len(x['negative_checks'])==20 and len(x['partial_interval_original_observations'])==8
for p in x['profiles']:
 assert p['all_target_fields_exact'] and p['native_trace_exact'] and p['unique_positions'] and p['indexed_records_audited']==20 and len(p['cores'])==2 and len(p['records'])==2
for case in {p['case'] for p in x['profiles']}:
 assert len({p['bam_sha256'] for p in x['profiles'] if p['case']==case})==1
assert all(n['exit'] and n['no_output_or_trace'] for n in x['negative_checks'])
assert all('query disagrees with full scan' in n['reason'] for n in x['negative_checks'] if n['case']=='stale_append')
assert all(n['native_refused'] and n['no_output_or_trace'] for n in x['partial_interval_original_observations'])
counts={}
for name in ['cargo','examples']:
 s=(R/'tests/work'/f'caller-index-{name}.log').read_text();rows=re.findall(r'test result: (\w+)\. (\d+) passed; (\d+) failed; (\d+) ignored',s)
 assert rows and all(a=='ok' and c=='0' for a,b,c,d in rows)
 counts[name]={'passed':sum(int(b) for a,b,c,d in rows),'ignored':sum(int(d) for a,b,c,d in rows)}
s=(R/'tests/work/caller-index-clippy.log').read_text();assert 'Finished' in s and 'error:' not in s
v={'stage':99,'baseline':'f223d9359501f7a92fe8c6c23e25559a7505785c','whole_contig_union_subgate_passed':True,'general_interval_release_gate_passed':False,'complete_original_equivalent_comparisons':36,'native_equivalent_mode_checks':72,'separate_partial_original_observations':8,'native_index_negative_checks':20,'target_field_differences_in_admitted_cases':0,'mandatory_scan_integrity_audit':True,'no_speedup_claim':True,'public_command_enabled':False,'test_counts':counts,'clippy_all_targets_warnings_denied':True,'historical_regression':r}
paths=sorted([*R.glob('scripts/caller_index*.py'),*R.glob('docs/caller-index*.json'),R/'tests/bam_ownership_audit.rs',R/'docs/CALLER-INDEX-INVARIANCE.md',R/'docs/CALLER-RELEASE-GATES.md'])
v['sha256']={str(p.relative_to(R)):hashlib.sha256(p.read_bytes()).hexdigest() for p in paths if p.name!='caller-index-verification.json'}
(R/'docs/caller-index-verification.json').write_text(json.dumps(v,indent=2)+'\n');print('whole-contig subgate verified; partial-domain release gate still blocked',counts)
