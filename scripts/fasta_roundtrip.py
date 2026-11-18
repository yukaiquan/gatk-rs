#!/usr/bin/env python3
"""Read generated FASTA/FAI/dictionary files with both engines, including short-line FAI geometry."""
import hashlib,json,pathlib,subprocess
root=pathlib.Path(__file__).resolve().parents[1];work=root/'tests/work/fasta-roundtrip';work.mkdir(parents=True,exist_ok=True)
jar=root/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar';assert hashlib.file_digest(jar.open('rb'),'sha256').hexdigest()==json.loads((root/'docs/upstream-lock.json').read_text())['local_jar_sha256']
b=subprocess.run([str(root/'scripts/cargo-local'),'build','--locked','--message-format=json'],capture_output=True,text=True,check=True);binary=next(json.loads(l)['executable'] for l in b.stdout.splitlines() if json.loads(l).get('executable'))
report=[]
for name,source in [('gatk_short',root/'tests/work/fasta-differential/point/gatk.fa'),('rust_short',root/'tests/work/fasta-differential/point/rust.fa'),('rust_multi',root/'tests/work/fasta-differential/whole/rust.fa')]:
 rows=[]
 for engine,cmd in [('gatk',['java','-XX:-UsePerfData','-jar',str(jar)]),('rust',[binary])]:
  out=work/(name+'.'+engine+'.fa');paths=[out,pathlib.Path(str(out)+'.fai'),out.with_suffix('.dict')]
  for p in paths:p.unlink(missing_ok=True)
  r=subprocess.run(cmd+['FastaReferenceMaker','-R',str(source),'-O',str(out)],capture_output=True,timeout=90);rows.append(dict(engine=engine,exit=r.returncode,stdout=r.stdout.decode(),outputs=[p.read_text() if p.exists() else None for p in paths]))
 good=all(r['exit']==0 and not r['stdout'] and all(v is not None for v in r['outputs']) for r in rows) and rows[0]['outputs']==rows[1]['outputs'];assert good,rows;report.append(dict(case=name,results=rows,**{'pass':good}));print(name,good,flush=True)
(root/'docs/fasta-roundtrip-results.json').write_text(json.dumps(report,indent=2)+'\n')
