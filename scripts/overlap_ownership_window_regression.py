#!/usr/bin/env python3
"""Preserve milestone-93 direct trimmer, full-command window traces and corrupt-input guards."""
import pathlib,subprocess,json,sys,concurrent.futures
R=pathlib.Path(__file__).resolve().parents[1]
paths=['docs/event-window-unit-results.json','docs/event-window-trace-results.json','docs/event-window-guard-results.json']
old={p:subprocess.check_output(['git','show','HEAD:'+p],cwd=R) for p in paths}
def run(script):
 with (R/'tests/work'/('ownership-prior-'+script+'.log')).open('w') as out:
  subprocess.run([sys.executable,str(R/'scripts'/script)],cwd=R,stdout=out,stderr=subprocess.STDOUT,check=True)
try:
 with concurrent.futures.ThreadPoolExecutor(max_workers=3) as pool:
  list(pool.map(run,['event_window_differential.py','event_window_trace.py','event_window_guards.py']))
 for p in paths[:2]:assert json.loads(old[p])==json.loads((R/p).read_text())
 a=json.loads(old[paths[2]]);b=json.loads((R/paths[2]).read_text())
 assert a['public_example_absent']==b['public_example_absent']
 for u,v in zip(a['cases'],b['cases'],strict=True):
  assert all(u[k]==v[k] for k in ['case','exit','artifact_absent','PATH_empty'])
  assert u['error'].split('Err` value: ')[-1].split('\n')[0]==v['error'].split('Err` value: ')[-1].split('\n')[0]
 (R/'docs/overlap-ownership-window-regression.json').write_text(json.dumps({'stage':96,'direct_trimmer_cases':34,'full_original_window_trace_commands':6,'corruption_guards':2,'all_results_unchanged':True,'historical_reports_preserved':paths},indent=2)+'\n')
finally:
 for p,data in old.items():(R/p).write_bytes(data)
