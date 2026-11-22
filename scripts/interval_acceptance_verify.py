#!/usr/bin/env python3
"""Verify scoped interval acceptance without claiming general interval/CLI support."""
import pathlib,json,subprocess,hashlib
R=pathlib.Path(__file__).resolve().parents[1];TREE='6f5ccb655ce8adce2858ae1b40c737987648219f'
def read(name):return json.loads((R/'docs'/name).read_text())
a=read('interval-acceptance-results.json');b=read('interval-edge-results.json');r=read('interval-acceptance-regression.json')
assert len(a['checks'])==80 and len(a['guards'])==64 and a['original_commands']==72
assert len(b['checks'])==16 and not b['guards'] and b['original_commands']==8
for d in [a,b]:
 assert d['synthetic_only'] and d['temporary_fixtures_removed'] and not d['implementation_expanded'] and not d['CLI_enabled']
 for c in d['checks']:
  assert all(c[k] for k in ['fields_exact','equivalent_request_bytes_exact','request_activity_only','duplicate_output_absent'])
  assert c['records'] and len({tuple(x['site']) for x in c['records']})==len(c['records'])
assert {c['request_form'] for c in a['checks']}=={'single','duplicate','overlap','reversed_overlap','adjacent'}
assert {c['request_form'] for c in b['checks']}=={'touch_read_edges'}
for g in a['guards']:
 assert g['rust_refused'] and g['no_output']
 if g['case'] in ['cuts_read','active_endpoint','disconnected']:assert g['original_exit']==0 and len(g['original_records'])==1
 else:assert g['original_exit']==2 and g['original_records'] is None
assert r['selected_results_unchanged'] and r['historical_JSON_restored'] and r['clippy'] and r['fmt']
assert r['counts']=={'tests':{'passed':200,'ignored':6},'examples':{'passed':65,'ignored':0}}
subprocess.run(['git','diff','--exit-code',TREE,'--','src','tests','Cargo.toml','Cargo.lock','LICENSE'],cwd=R,check=True)
for p in subprocess.check_output(['git','ls-tree','-r','--name-only',TREE,'docs'],cwd=R,text=True).splitlines():
 if p.endswith('.json'):assert subprocess.check_output(['git','show',TREE+':'+p],cwd=R)==(R/p).read_bytes(),p
result=dict(stage=109,baseline='5fd7e98e8870908453cc0883594b4df17649a79f',validation_only=True,source_and_Rust_tests_unchanged=True,original_commands=80,positive_scan_index_checks=96,negative_refusals=64,request_domain_activity_verified=True,original_boundary_diagnostics_exact=True,general_interval_support=False,CLI_enabled=False,reference_and_M5_unchanged=True,regression=r,remaining_gates='General boundary/disconnected/padded/shared requests, input/resource-scale acceptance, and final user entry/parser/output acceptance remain incomplete.')
paths=['docs/INTERVAL-ACCEPTANCE.md','docs/interval-acceptance-results.json','docs/interval-edge-results.json','docs/interval-acceptance-regression.json','NOTICE']+[str(p.relative_to(R)) for p in R.glob('scripts/interval_acceptance*.py')]
result['sha256']={p:hashlib.sha256((R/p).read_bytes()).hexdigest() for p in paths}
(R/'docs/interval-acceptance-verification.json').write_text(json.dumps(result,indent=2)+'\n')
print('96 positives, 64 refusals verified; source/defaults/M5 unchanged; no CLI released')
