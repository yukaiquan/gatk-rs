#!/usr/bin/env python3
"""Verify normal-error/no-clobber evidence without claiming crash-atomic publication."""
import pathlib,json,re,hashlib,subprocess
R=pathlib.Path(__file__).resolve().parents[1]
def read(n):return json.loads((R/'docs'/n).read_text())
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
x=read('output-publication-results.json');assert len(x['checks'])==13
assert x['temporary_fixture_removed'] and x['normal_failure_rollback_verified']
assert not x['crash_atomic_pair'] and not x['cross_directory_pair_supported'] and not x['public_command_enabled']
assert {v['case'] for v in x['checks']}=={'success','retry_existing_pair','vcf_directory','trace_directory','existing_vcf','existing_trace','dangling_symlink','same_path','alias_path','missing_parent','different_parents','actual_write_failure','input_path'}
for v in x['checks']:
 if v['case']=='success':assert v['success'] and v['target_fields_unchanged'] and v['no_staging_artifacts']
 else:assert v['refused'] and v['existing_tree_preserved'] and v['no_new_artifacts']
counts={}
for name in ['all-tests','examples']:
 s=(R/'tests/work'/f'output-publication-{name}.log').read_text();rows=re.findall(r'test result: (\w+)\. (\d+) passed; (\d+) failed; (\d+) ignored',s)
 assert rows and all(a=='ok' and c=='0' for a,b,c,d in rows)
 counts[name]={'passed':sum(int(b) for a,b,c,d in rows),'ignored':sum(int(d) for a,b,c,d in rows)}
assert counts=={'all-tests':{'passed':206,'ignored':5},'examples':{'passed':65,'ignored':0}},counts
log=(R/'tests/work/output-publication-all-tests.log').read_text()
assert len(re.findall(r'test output_pair::unix::tests::\w+ \.\.\. ok',log))==8
clippy=(R/'tests/work/output-publication-clippy.log').read_text();assert 'Finished' in clippy and 'error:' not in clippy
prefix='#[test]\n#[ignore = "input-driven independent activity attachment audit"]'
old=subprocess.check_output(['git','show','120fccbcff1471976e04976b41e364131f3e46d7:tests/bam_ownership_audit.rs'],cwd=R).decode();new=(R/'tests/bam_ownership_audit.rs').read_text()
assert old.split(prefix)[0]==new.split(prefix)[0]
main=subprocess.check_output(['git','show','120fccbcff1471976e04976b41e364131f3e46d7:src/main.rs'],cwd=R);assert main==(R/'src/main.rs').read_bytes()
r=read('output-publication-regression.json');assert r['all_comparisons_unchanged'] and r['historical_reports_restored']
v=dict(stage=106,baseline='b485a324728fb2c10d1e5ecfa922f147172ae4ab',normal_error_output_fix_verified=True,preexisting_entries_preserved=True,actual_caller_scenarios=13,writer_unit_tests=8,injected_io_boundaries=10,compute_flow_unchanged=True,compute_flow_sha256=hashlib.sha256(new.split(prefix)[0].encode()).hexdigest(),public_main_unchanged=True,crash_atomic_pair=False,cross_directory_pair_supported=False,cleanup_failure_must_be_reported=True,experimental_entry_enabled=False,test_counts=counts,historical_regression=r,license='Original code using standard libraries; no new dependency. Existing LICENSE/NOTICE retained.')
paths=[R/'src/output_pair.rs',R/'src/lib.rs',R/'tests/bam_ownership_audit.rs',*R.glob('scripts/output_publication*.py'),*R.glob('docs/output-publication*.json'),R/'docs/OUTPUT-PUBLICATION.md',R/'docs/CALLER-RELEASE-GATES.md',R/'docs/EXPERIMENTAL-CALLER-MILESTONE.md',R/'NOTICE']
v['sha256']={str(p.relative_to(R)):sha(p) for p in sorted(paths) if p.name!='output-publication-verification.json'}
(R/'docs/output-publication-verification.json').write_text(json.dumps(v,indent=2)+'\n');print('ordinary rollback/no-clobber verified; pair is not crash-atomic; caller entry remains closed',counts)
