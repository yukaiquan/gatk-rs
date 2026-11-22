#!/usr/bin/env python3
"""Validate the limited inactive policy and preserve historical regression evidence."""
import json,pathlib,subprocess,hashlib,re
R=pathlib.Path(__file__).resolve().parents[1];TREE='7469abcf5bf36d3632fb076d85035e6cb41c61ee'
def old(p):return subprocess.check_output(['git','show',TREE+':'+p],cwd=R)
def read(p):return json.loads((R/'docs'/p).read_text())
def sha(p):return hashlib.sha256((R/p).read_bytes()).hexdigest()
x=read('inactive-caller-results.json');a=x['cases'];assert len(a)==112
assert sum(r['rust_exit']==0 for r in a)==16
for r in a:
 assert r['original_exit']==0 and r['original_records']==0 and not any(v[2] for v in r['original_regions'])
 success=r['case'] in ['covered_whole','covered_interval'] and r['policy']=='covered_reference'
 assert (r['rust_exit']==0)==success and r['no_output_on_failure']
 if success:assert r['rust_header_only']
obs=read('inactive-caller-observations.json');assert len(obs['cases'])==112 and all(r['rust_exit'] and r['original_exit']==0 for r in obs['cases'])
g=read('inactive-caller-guards.json');assert len(g['guards'])==7 and g['active_call_both_policies_byte_identical']
assert all(r['refused'] and r['existing_files_unchanged'] and r['no_new_output_or_staging'] for r in g['guards'])
api=read('shared-caller-api-results.json');assert len(api['checks'])==18 and all(r['baseline_bytes_exact'] and r['original_fields_exact'] for r in api['checks'])
output=read('output-publication-results.json');assert len(output['checks'])==13 and output['normal_failure_rollback_verified']
for p in ['docs/shared-caller-api-results.json','docs/output-publication-results.json']:
 before=old(p);assert json.loads(before)==json.loads((R/p).read_bytes()),p
 (R/p).write_bytes(before)
counts={}
for name in ['tests','examples']:
 s=(R/'tests/work'/f'inactive-{name}.log').read_text();rows=re.findall(r'test result: (\w+)\. (\d+) passed; (\d+) failed; (\d+) ignored',s)
 assert rows and all(v[0]=='ok' and v[2]=='0' for v in rows)
 counts[name]={'passed':sum(int(v[1]) for v in rows),'ignored':sum(int(v[3]) for v in rows)}
assert counts=={'tests':{'passed':200,'ignored':6},'examples':{'passed':65,'ignored':0}}
clippy=(R/'tests/work/inactive-clippy.log').read_text();assert 'Finished' in clippy and 'error:' not in clippy
subprocess.run([R/'scripts/cargo-local','fmt','--all','--','--check'],cwd=R,check=True)
for p in ['src/main.rs','src/reference.rs','src/output_pair.rs','Cargo.toml','Cargo.lock','LICENSE']:
 assert old(p)==(R/p).read_bytes(),p
before=old('src/bounded_caller/mod.rs').decode();after=(R/'src/bounded_caller/mod.rs').read_text()
assert before[before.index('    if shared_snp_events'):before.index('    let vcf = format!')]==after[after.index('    if shared_snp_events'):after.index('    let mut vcf = format!')]
assert 'inactive: InactivePolicy::Reject' in (R/'tests/bam_ownership_audit.rs').read_text()
result=dict(stage=108,baseline='160fe7085634b2090a882b4bc56073c958c62c2f',original_commands=28,rust_matrix_checks=112,opt_in_successes=16,refusals=96,additional_guards=7,existing_active_policies_byte_equal=True,existing_gatk_scan_index_comparisons=18,existing_profile_checks=7,existing_default_refusals=6,output_safety_scenarios=13,tests=counts,strict_clippy=True,reference_and_M5_unchanged=True,default_reject_preserved=True,CLI_enabled=False,historical_evidence_preserved=True,entire_historical_chain_rerun=False,scope='One fully covered, zero-evidence, exact-reference single-M domain; WholeContig/QuietInterval only; depth 4..128; other inactive cases refused.',license='Original project code and synthetic tests; existing licenses retained; no new runtime dependency or real data.')
paths=['src/bounded_caller/mod.rs','tests/bam_ownership_audit.rs','tests/bounded_caller_api.rs','docs/INACTIVE-CALLER.md','NOTICE']+[str(p.relative_to(R)) for p in R.glob('scripts/inactive_caller*.py')]+['docs/inactive-caller-results.json','docs/inactive-caller-observations.json','docs/inactive-caller-guards.json']
result['sha256']={p:sha(p) for p in paths}
(R/'docs/inactive-caller-verification.json').write_text(json.dumps(result,indent=2)+'\n')
print('Inactive subset verified; defaults/M5/CLI unchanged; selected regressions passed')
