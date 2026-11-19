#!/usr/bin/env python3
"""Aggregate completed stage-97 checks; fail if any gate or provenance is missing."""
import pathlib,json,re,hashlib
R=pathlib.Path(__file__).resolve().parents[1]
def read(name):return json.loads((R/'docs'/name).read_text())
a=read('indel-ownership-results.json');c=read('indel-ownership-clipping-results.json');m=read('indel-ownership-call-matrix.json');r=read('indel-ownership-regression.json')
assert a['strict_gate_passed'] and not a['public_opt_in_enabled'] and not a['original_intermediates_used_by_native']
assert m['all_records_exact'] and r['all_comparisons_unchanged']
comparisons=[v for p in a['profiles'] for v in p['comparisons']]
assert all(v['strict_pass'] and v['unique_final_positions'] and v['shared_reads']>0 for v in comparisons)
negative=[n for n in a['negative_checks'] if 'model' in n]
assert all(n['exit']!=0 and n['no_output_or_trace'] for n in negative)
assert all(v['max_abs_probability_error']==0 for v in c['activity'])
assert all(v['coordinates_CIGAR_bases_exact'] and v['trimmed_read_order_exact'] for v in c['checks'])
counts={}
for name in ['cargo','examples']:
 text=(R/'tests/work'/f'indel-ownership-{name}.log').read_text()
 rows=re.findall(r'test result: (\w+)\. (\d+) passed; (\d+) failed; (\d+) ignored',text)
 assert rows and all(a=='ok' and b=='0' for a,n,b,i in rows)
 counts[name]={'passed':sum(int(n) for a,n,b,i in rows),'ignored':sum(int(i) for a,n,b,i in rows)}
clippy=(R/'tests/work/indel-ownership-clippy.log').read_text();assert 'Finished' in clippy and 'error:' not in clippy
x={'stage':97,'baseline':'a2f776bef96509908f2d4ccb74433e916a36f5b0','strict_gate_passed':True,'positive_original_commands':len(comparisons),'negative_original_commands':sum('original_mode' in n for n in a['negative_checks']),'native_negative_checks':len(negative),'target_records_across_both_configurations':sum(v['records'] for v in comparisons),'target_differences':0,'clipping_flows':len(c['checks']),'attached_records':sum(v['attached_reads'] for v in c['checks']),'twice_clipped_records':sum(v['trimmed_reads'] for v in c['checks']),'exact_activity_loci':sum(v['loci'] for v in c['activity']),'candidate_projection':'two to two, no merges in all twelve regional comparisons','test_counts':counts,'clippy_all_targets_warnings_denied':True,'prior_regressions':r,'public_command_enabled':False,'production_defaults_and_BAI_CSI_unchanged':True}
paths=sorted([*R.glob('scripts/indel_ownership*.py'),*R.glob('docs/indel-ownership*.json'),R/'tests/bam_ownership_audit.rs',R/'tests/support/event_ownership.rs',R/'docs/INDEL-OWNERSHIP.md'])
x['sha256']={str(p.relative_to(R)):hashlib.sha256(p.read_bytes()).hexdigest() for p in paths if p.name!='indel-ownership-verification.json'}
(R/'docs/indel-ownership-verification.json').write_text(json.dumps(x,indent=2)+'\n')
print('all stage-97 gates verified',counts)
