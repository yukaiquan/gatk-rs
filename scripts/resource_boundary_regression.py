#!/usr/bin/env python3
"""Rerun interval and selected caller regressions without rewriting historical evidence."""
import pathlib, subprocess, sys, json
R=pathlib.Path(__file__).resolve().parents[1]
paths=subprocess.check_output(['git','ls-files','docs/*.json'],cwd=R,text=True).splitlines()
before={p:(R/p).read_bytes() for p in paths}
try:
 for name,args in [('interval_acceptance_audit.py',[]),('interval_acceptance_audit.py',['--edges']),('interval_acceptance_regression.py',[])]:
  label=name+('-edges' if args else '')
  with (R/'tests/work'/('resource-regression-'+label+'.log')).open('w') as log:
   subprocess.run([sys.executable,R/'scripts'/name,*args],cwd=R,stdout=log,stderr=subprocess.STDOUT,check=True)
 result=json.loads((R/'docs/interval-acceptance-regression.json').read_text())
 result.update(stage=110,interval_audit_rerun=True,interval_edges_rerun=True)
finally:
 for p,data in before.items():(R/p).write_bytes(data)
(R/'docs/resource-boundary-regression.json').write_text(json.dumps(result,indent=2)+'\n')
print(json.dumps(result,indent=2))
