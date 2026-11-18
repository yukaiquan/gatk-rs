#!/usr/bin/env python3
import hashlib,json,pathlib,subprocess,concurrent.futures
from fasta_fixtures import write_reference
root=pathlib.Path(__file__).resolve().parents[1];work=root/'tests/work/fasta-errors';work.mkdir(parents=True,exist_ok=True)
jar=root/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar';assert hashlib.file_digest(jar.open('rb'),'sha256').hexdigest()==json.loads((root/'docs/upstream-lock.json').read_text())['local_jar_sha256']
b=subprocess.run([str(root/'scripts/cargo-local'),'build','--locked','--message-format=json'],capture_output=True,text=True,check=True);binary=next(json.loads(l)['executable'] for l in b.stdout.splitlines() if json.loads(l).get('executable'))
cases=[('unknown',['-L','missing']),('out_of_bounds',['-L','chr1:1-20']),('missing_fai',[]),('missing_dict',[]),('duplicate_width',['--line-width','5','--line-width','6'])]
def run(c):
 name,args=c;directory=work/name;directory.mkdir(exist_ok=True);source=directory/'ref.fa';write_reference(source,[('chr1','ACGT')])
 if name=='missing_fai':pathlib.Path(str(source)+'.fai').unlink()
 if name=='missing_dict':source.with_suffix('.dict').unlink()
 rows=[]
 for engine,cmd in [('gatk',['java','-XX:-UsePerfData','-jar',str(jar)]),('rust',[binary])]:
  out=directory/(engine+'.fa');paths=[out,pathlib.Path(str(out)+'.fai'),out.with_suffix('.dict')]
  for p in paths:p.unlink(missing_ok=True)
  r=subprocess.run(cmd+['FastaReferenceMaker','-R',str(source),'-O',str(out)]+args,capture_output=True,timeout=90);rows.append(dict(engine=engine,exit=r.returncode,stdout=r.stdout.decode(),outputs=[p.read_text() if p.exists() else None for p in paths]));(directory/(engine+'.stderr')).write_bytes(r.stderr)
 expected=1 if name=='duplicate_width' else 2;good=all(r['exit']==expected and not r['stdout'] and r['outputs']==[None,None,None] for r in rows);print(name,good,flush=True);return dict(case=name,results=rows,**{'pass':good})
with concurrent.futures.ThreadPoolExecutor(max_workers=3) as pool:report=list(pool.map(run,cases))
(root/'docs/fasta-error-differential-results.json').write_text(json.dumps(report,indent=2)+'\n')
assert all(r['pass'] for r in report),report
