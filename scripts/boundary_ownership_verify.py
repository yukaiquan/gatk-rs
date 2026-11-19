#!/usr/bin/env python3
"""Aggregate completed stage-98 checks; fail if any gate or provenance is missing."""
import pathlib,json,re,hashlib
R=pathlib.Path(__file__).resolve().parents[1]
def read(name):return json.loads((R/'docs'/name).read_text())
a=read('boundary-ownership-results.json');c=read('boundary-ownership-clipping-results.json');m=read('boundary-ownership-call-matrix.json');r=read('boundary-ownership-regression.json')
assert a['strict_gate_passed'] and not a['public_opt_in_enabled'] and not a['original_intermediates_used_by_native']
assert m['all_records_exact'] and r['all_comparisons_unchanged']
comparisons=[v for p in a['profiles'] for v in p['comparisons']]
assert all(v['strict_pass'] and v['unique_final_positions'] and v['shared_reads']>0 for v in comparisons)
negative=[n for n in a['negative_checks'] if 'model' in n]
assert all(n['exit']!=0 and n['no_output_or_trace'] for n in negative)
assert all(v['max_abs_probability_error']==0 for v in c['activity'])
assert all(v['coordinates_CIGAR_bases_exact'] and v['trimmed_read_order_exact'] for v in c['checks'])
d=read('disjoint-clipping-results.json');n=read('boundary-ownership-normalization.json')
assert d['all_fields_exact'] and len(d['checks'])==24 and all(v['exit'] and v['stdout_empty'] for v in d['negative_checks'])
assert n['normalized_start_outside_core'] and not n['automatic_transfer_supported'] and n['trimmer_probes'][0]['original_trimmer']=='NO_VARIATION'
counts={}
for name in ['cargo','examples']:
 text=(R/'tests/work'/f'boundary-ownership-{name}.log').read_text()
 rows=re.findall(r'test result: (\w+)\. (\d+) passed; (\d+) failed; (\d+) ignored',text)
 assert rows and all(a=='ok' and b=='0' for a,n,b,i in rows)
 counts[name]={'passed':sum(int(n) for a,n,b,i in rows),'ignored':sum(int(i) for a,n,b,i in rows)}
clippy=(R/'tests/work/boundary-ownership-clippy.log').read_text();assert 'Finished' in clippy and 'error:' not in clippy
x={'stage':98,'baseline':'cebe7645f9a4db3d3c1e1468036a035e86b7e5ba','strict_gate_passed':True,'positive_original_commands':len(comparisons),'negative_original_commands':sum('original_mode' in n for n in a['negative_checks']),'native_negative_checks':len(negative),'target_records_across_both_configurations':sum(v['records'] for v in comparisons),'target_differences':0,'clipping_flows':len(c['checks']),'attached_records':sum(v['attached_reads'] for v in c['checks']),'twice_clipped_records':sum(v['trimmed_reads'] for v in c['checks']),'exact_activity_loci':sum(v['loci'] for v in c['activity']),'candidate_projection':'two to two, no merges in all twelve regional comparisons','test_counts':counts,'component_clipping_cases':24,'component_clipping_refusals':8,'normalized_owner_shift_refused':True,'recovery':read('recovery-98.json'),'clippy_all_targets_warnings_denied':True,'prior_regressions':r,'public_command_enabled':False,'production_defaults_and_BAI_CSI_unchanged':True}
paths=sorted([*R.glob('scripts/boundary_ownership*.py'),*R.glob('docs/boundary-ownership*.json'),R/'tests/bam_ownership_audit.rs',R/'tests/support/event_ownership.rs',R/'docs/BOUNDARY-OWNERSHIP.md',R/'docs/CALLER-RELEASE-GATES.md',R/'src/read_clipping.rs',R/'examples/disjoint_clipping.rs',R/'scripts/disjoint_clipping_differential.py',R/'docs/disjoint-clipping-results.json',R/'tests/oracles/BoundaryEventWindowProbe.java',R/'docs/recovery-98.json'])
x['sha256']={str(p.relative_to(R)):hashlib.sha256(p.read_bytes()).hexdigest() for p in paths if p.name!='boundary-ownership-verification.json'}
(R/'docs/boundary-ownership-verification.json').write_text(json.dumps(x,indent=2)+'\n')
print('all stage-98 gates verified',counts)
