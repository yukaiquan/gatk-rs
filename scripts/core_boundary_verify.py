#!/usr/bin/env python3
import pathlib,json,subprocess,hashlib
R=pathlib.Path(__file__).resolve().parents[1];r=json.loads((R/'docs/core-boundary-calls.json').read_text());cases={x['snp_position']:x for x in r['checks']}
assert len(cases)==4 and all(c['production_refused'] for c in cases.values())
for pos in [500,507]:
 c=cases[pos];assert [x[1] for x in c['original_records']]==['550'];assert 'no unique active-core start owner' in c['temporary_candidates'][0]['diagnostic']
c=cases[508];assert c['temporary_candidates'][0]['records']==c['original_records'];assert [x[1] for x in c['original_records']]==['508','550']
assert cases[550]['original_records']==[] and cases[550]['temporary_candidates'][0]['exit']!=0
assert [x['original_core_and_padded'] for x in r['original_trimming']]==[[550,550,475,625],[550,550,475,625],[508,550,475,625]]
log=(R/'tests/work/core-boundary-guards.log').read_text();assert '3 passed; 0 failed' in log and 'overlapping_cores_never_assign_twice ... ok' in log
base='6d3ad7f2a47174dcf96f44b1329df68088750cf0';subprocess.run(['git','diff','--exit-code',base,'--','src','examples','Cargo.toml','Cargo.lock'],cwd=R,check=True)
for p in ['docs/low-quality-stages.json','docs/low-quality-pipeline.json','docs/low-quality-verification.json']:
 assert (R/p).read_bytes()==subprocess.check_output(['git','show',base+':'+p],cwd=R)
files=['scripts/core_boundary_audit.py','tests/oracles/CoreBoundaryWindowProbe.java','docs/core-boundary-calls.json']
(R/'docs/core-boundary-verification.json').write_text(json.dumps(dict(stage=117,original_calls=4,original_trimmer_cases=3,production_refusals=4,ownership_guard_tests=3,production_unchanged=True,milestone116_evidence_preserved=True,full_quality_matrix_rerun=False,sha256={p:hashlib.sha256((R/p).read_bytes()).hexdigest() for p in files}),indent=2)+'\n')
print('Core-boundary slice verified; no admission or runtime changes')
