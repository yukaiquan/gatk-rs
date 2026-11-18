#!/usr/bin/env python3
import concurrent.futures,hashlib,json,pathlib,subprocess
from fasta_fixtures import write_reference
root=pathlib.Path(__file__).resolve().parents[1];work=root/'tests/work/fasta-differential';work.mkdir(parents=True,exist_ok=True)
jar=root/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar';assert hashlib.file_digest(jar.open('rb'),'sha256').hexdigest()==json.loads((root/'docs/upstream-lock.json').read_text())['local_jar_sha256']
b=subprocess.run([str(root/'scripts/cargo-local'),'build','--locked','--message-format=json'],capture_output=True,text=True,check=True);binary=next(json.loads(l)['executable'] for l in b.stdout.splitlines() if json.loads(l).get('executable'))
refs=[('chr2','acgtNRYswkmBDHV'+'ACGT'*18),('chr1','TTGCAACGTAGCTAG')]
cases=[('whole',[],{}),('point',['-L','chr2:8-8'],{}),('boundary',['-L','chr2:6-10'],{}),('edges',['-L','chr2:1-1','-L','chr2:87-87'],{}),('overlap',['-L','chr2:2-10','-L','chr2:6-15'],{}),('adjacent',['-L','chr2:2-7','-L','chr2:8-10'],{}),('disjoint',['-L','chr2:1-4','-L','chr2:20-27'],{}),('dictionary_order',['-L','chr1','-L','chr2:2-8'],{}),('wrap',['--line-width','5'],{}),('one_column',['-L','chr1','--line-width','1'],{}),('crlf',['-L','chr2:6-17'],{'newline':b'\r\n'}),('no_final_newline',['-L','chr1:13-15'],{'final_newline':False}),('bed',['-L','{bed}'],{}),('no_m5',[],{'md5':False})]
def run(case):
 name,args,options=case;directory=work/name;directory.mkdir(exist_ok=True);source=directory/'input.fa';write_reference(source,refs,**options);bed=directory/'regions.bed';bed.write_text('chr2\t2\t10\nchr1\t0\t3\n');args=[str(bed) if a=='{bed}' else a for a in args];rows=[]
 for engine,cmd in [('gatk',['java','-XX:-UsePerfData','-jar',str(jar)]),('rust',[binary])]:
  out=directory/(engine+'.fa');paths=[out,pathlib.Path(str(out)+'.fai'),out.with_suffix('.dict')]
  for p in paths:p.unlink(missing_ok=True)
  r=subprocess.run(cmd+['FastaReferenceMaker','-R',str(source),'-O',str(out)]+args,capture_output=True,timeout=90);(directory/(engine+'.stderr')).write_bytes(r.stderr)
  rows.append(dict(engine=engine,exit=r.returncode,stdout=r.stdout.decode(),fasta=paths[0].read_text() if paths[0].exists() else None,fai=paths[1].read_text() if paths[1].exists() else None,dictionary=paths[2].read_text() if paths[2].exists() else None))
 good=all(row['exit']==0 and not row['stdout'] and row['fasta'] for row in rows) and all(rows[0][k]==rows[1][k] for k in ['fasta','fai','dictionary']);print(name,good,flush=True);return dict(case=name,results=rows,**{'pass':bool(good)})
with concurrent.futures.ThreadPoolExecutor(max_workers=3) as pool:report=list(pool.map(run,cases))
(root/'docs/fasta-differential-results.json').write_text(json.dumps(report,indent=2)+'\n');assert all(r['pass'] for r in report),report
