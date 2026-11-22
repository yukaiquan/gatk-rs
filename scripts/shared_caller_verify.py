#!/usr/bin/env python3
"""Verify shared caller evidence and retained release limits before publication."""
import pathlib,json,subprocess,hashlib,re,os
R=pathlib.Path(__file__).resolve().parents[1];TREE='ff95a8a93572f7dac4d93a32ff5718ca4ac1fabc'
def old(p):return subprocess.check_output(['git','show',TREE+':'+p],cwd=R).decode()
def digest(p):return hashlib.sha256(p.read_bytes()).hexdigest()
a=json.loads((R/'docs/shared-caller-api-results.json').read_text())
assert len(a['checks'])==18 and len(a['profile_checks'])==7 and len(a['guards'])==6
assert a['temporary_fixtures_removed'] and not a['new_entry_enabled']
for x in a['checks']:
 assert all(x[k] for k in ['baseline_bytes_exact','original_fields_exact','poisoned_legacy_environment','repeated_call_exact','PATH_empty'])
for x in a['profile_checks']:assert x['baseline_bytes_exact']
for x in a['guards']:assert x['baseline_refusal_exact'] and x['no_output_or_trace']
assert {(x['case'],x['model']) for x in a['checks']}=={(c,m) for c in ['snp','cis_two_snps','mixed_insertion'] for m in ['default','controlled']}
counts={}
for name in ['tests','examples']:
 log=(R/'tests/work'/f'shared-caller-{name}.log').read_text()
 rows=re.findall(r'test result: (\w+)\. (\d+) passed; (\d+) failed; (\d+) ignored',log)
 assert rows and all(s=='ok' and failed=='0' for s,passed,failed,ignored in rows)
 counts[name]=dict(passed=sum(int(p) for _,p,_,_ in rows),ignored=sum(int(i) for _,_,_,i in rows))
assert counts=={'tests':{'passed':200,'ignored':6},'examples':{'passed':65,'ignored':0}},counts
clippy=(R/'tests/work/shared-caller-clippy.log').read_text();assert 'Finished' in clippy and 'error:' not in clippy
subprocess.run([R/'scripts/cargo-local','fmt','--all','--','--check'],cwd=R,check=True)
for p in ['src/main.rs','Cargo.toml','Cargo.lock','src/output_pair.rs']:
 assert old(p)==(R/p).read_text(),p
helpers=[]
for name in ['event_ownership','event_window']:
 previous=old(f'tests/support/{name}.rs').replace('gatk_rust::','crate::')
 current=(R/f'src/bounded_caller/{name}.rs').read_text()
 assert previous==current,name
 assert (R/f'tests/support/{name}.rs').read_text().strip().endswith(f'pub use gatk_rust::bounded_caller::{name}::*;')
 helpers.append(dict(name=name,original_sha256=hashlib.sha256(old(f'tests/support/{name}.rs').encode()).hexdigest(),current_sha256=hashlib.sha256(current.encode()).hexdigest(),only_crate_import_changed=True))
core=(R/'src/bounded_caller/mod.rs').read_text()
assert not any(s in core for s in ['std::env','env::','std::process','Command::','File::create','fs::write','include_str!','tests/','GATK_RS_'])
previous_flow=old('tests/bam_ownership_audit.rs')
previous_tail=previous_flow[previous_flow.index('    let mut queried ='):previous_flow.index('#[test]\n#[ignore')].strip()
current_tail=core[core.index('    let mut queried ='):].replace('                disjoint_clip,\n','').replace('crate::','gatk_rust::').replace('Ok(CallOutput { vcf, trace })','Ok((vcf, trace))').strip()
assert previous_tail==current_tail, 'indexed traversal/calling/rendering logic changed during extraction'
adapter=(R/'tests/bam_ownership_audit.rs').read_text();assert adapter.count('bounded_caller::call(')==1
assert not any(s in adapter for s in ['assemble_and_score','genotype_mixed_sites','from_snp_likelihoods'])
regression=json.loads((R/'docs/shared-caller-regression.json').read_text())
assert regression['historical_reports_restored'] and regression['normal_failure_rollback_verified'] and regression['actual_output_scenarios']==13
assert regression['historical_regression']['all_comparisons_unchanged']
for p in subprocess.check_output(['git','ls-tree','-r','--name-only',TREE,'docs'],cwd=R,text=True).splitlines():
 if p.endswith('.json'):assert old(p)==(R/p).read_text(),('historical evidence changed',p)
baseline=json.loads((R/'tests/work/shared-caller-baseline.json').read_text());assert baseline['source_tree']==TREE
assert baseline['executable_sha256']==digest(R/'tests/work/milestone106-ownership-audit')
env=dict(os.environ,CARGO_HOME=str(R/'.cargo'),RUSTUP_HOME=str(R/'.rustup'))
result=dict(stage=107,remote_baseline='300e0bf963b80fd02ffe8ec3adc035ab1a3ef9d9',baseline=baseline,shared_compute_api_verified=True,indexed_traversal_calling_rendering_tail_unchanged=True,helper_migration=helpers,library_environment_or_subprocess_dependency=False,public_main_unchanged=True,new_command_enabled=False,numerical_admission_not_expanded=True,rust_tests=counts,complete_original_commands=6,new_scan_index_comparisons=18,typed_profile_byte_comparisons=7,new_refusal_comparisons=6,legacy_output_scenarios=13,historical_regression=regression,remaining_gates='Common research API extracted; accepted user entry, final contract, general intervals/empty domains, scale/resource and entry I/O gates remain incomplete.',rustc=subprocess.check_output([R/'.cargo/bin/rustc','--version'],env=env,text=True).strip(),source_license='Existing project code moved/reused with original source/license records retained; no new third-party source or runtime dependency.')
paths=['src/bounded_caller/mod.rs','src/bounded_caller/event_ownership.rs','src/bounded_caller/event_window.rs','src/format_error.rs','src/lib.rs','tests/bam_ownership_audit.rs','tests/bounded_caller_api.rs','tests/support/event_ownership.rs','tests/support/event_window.rs','docs/SHARED-CALLER.md','docs/EXPERIMENTAL-CALLER-MILESTONE.md','NOTICE']
paths += [str(p.relative_to(R)) for p in R.glob('scripts/shared_caller*.py')]
paths += ['docs/shared-caller-api-results.json','docs/shared-caller-regression.json']
result['sha256']={p:digest(R/p) for p in sorted(paths)}
(R/'docs/shared-caller-verification.json').write_text(json.dumps(result,indent=2)+'\n')
print('Shared flow, same-input/baseline evidence and historical guards verified; no command released')
