#!/usr/bin/env python3
"""Capture pinned malformed-BAM error behavior separately from valid-data parity."""
import concurrent.futures,hashlib,json,pathlib,subprocess
root=pathlib.Path(__file__).resolve().parents[1];work=root/'tests/work/bam-errors';work.mkdir(parents=True,exist_ok=True)
jar=root/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar';assert hashlib.file_digest(jar.open('rb'),'sha256').hexdigest()==json.loads((root/'docs/upstream-lock.json').read_text())['local_jar_sha256']
b=subprocess.run([str(root/'scripts/cargo-local'),'build','--locked','--message-format=json'],capture_output=True,text=True,check=True);binary=next(json.loads(l)['executable'] for l in b.stdout.splitlines() if json.loads(l).get('executable'))
def run(name):
 source=root/'tests/work/bam-count-safety'/(name+'.bam');rows=[]
 for engine,cmd in [('gatk',['java','-XX:-UsePerfData','-jar',str(jar)]),('rust',[binary])]:
  out=work/(name+'.'+engine);out.unlink(missing_ok=True);r=subprocess.run(cmd+['CountReads','-I',str(source),'-O',str(out)],capture_output=True,timeout=90);(work/(name+'.'+engine+'.stderr')).write_bytes(r.stderr);rows.append(dict(engine=engine,exit=r.returncode,output=out.read_text() if out.exists() else None,stdout=r.stdout.decode()))
 strict=name in ['duplicate_aux','late_crc']
 good=rows[0]['exit']==(0 if strict else 3) and rows[1]['exit']==(2 if strict else 3) and rows[1]['output'] is None and not rows[1]['stdout'] and rows[0]['output']==('1' if strict else None) and rows[0]['stdout']==('Tool returned:\n1\n' if strict else '')
 print(name,good,flush=True);return dict(case=name,results=rows,classification='strict_rejection' if strict else 'matching_error',**{'pass':good})
with concurrent.futures.ThreadPoolExecutor(max_workers=3) as pool:report=list(pool.map(run,['truncated_record','late_record_error','bad_ref','invalid_cigar','late_crc','duplicate_aux']))
(root/'docs/bam-error-differential-results.json').write_text(json.dumps(report,indent=2)+'\n')
assert all(r['pass'] for r in report),report
