#!/usr/bin/env python3
"""Query the immutable, unsplit real upstream BAM using a GATK-built BAI."""
import pathlib,subprocess,json,hashlib,shutil
root=pathlib.Path(__file__).resolve().parents[1];work=root/'tests/work/bai-real';work.mkdir(parents=True,exist_ok=True)
meta=json.loads((root/'docs/pileup-real-source.json').read_text());original=root/meta['local_path'];assert hashlib.sha256(original.read_bytes()).hexdigest()==meta['sha256'];source=work/'input.bam';shutil.copyfile(original,source)
jar=root/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar';assert hashlib.file_digest(jar.open('rb'),'sha256').hexdigest()==json.loads((root/'docs/upstream-lock.json').read_text())['local_jar_sha256'];java=['java','-XX:-UsePerfData','-jar',str(jar)]
r=subprocess.run(java+['BuildBamIndex','-I',str(source),'-O',str(source.with_suffix('.bai'))],capture_output=True,timeout=90);assert r.returncode==0,r.stderr
b=subprocess.run([str(root/'scripts/cargo-local'),'build','--locked','--message-format=json'],capture_output=True,text=True,check=True);binary=next(json.loads(l)['executable'] for l in b.stdout.splitlines() if json.loads(l).get('executable'))
report=[]
for name,args in [('whole',['-L','chr1']),('overlap',['-L','chr1:1-500','-L','chr1:400-1000']),('empty_contig',['-L','chrM']),('point',['-L','chr1:100-100']),('duplicate',['-L','chr1','-L','chr1'])]:
 rows=[]
 for engine,cmd in [('gatk',java),('rust',[binary])]:
  out=work/(name+'.'+engine);out.unlink(missing_ok=True);r=subprocess.run(cmd+['CountReads','-I',str(source),'-O',str(out)]+args,capture_output=True,timeout=90);rows.append(dict(engine=engine,exit=r.returncode,stdout=r.stdout.decode(),output=out.read_text() if out.exists() else None));(work/(name+'.'+engine+'.stderr')).write_bytes(r.stderr)
 good=all(x['exit']==0 and x['output'] is not None for x in rows) and all(rows[0][k]==rows[1][k] for k in ['stdout','output']);print(name,good,flush=True);report.append(dict(case=name,results=rows,**{'pass':good}))
(root/'docs/bai-real-results.json').write_text(json.dumps(dict(source_sha256=meta['sha256'],cases=report),indent=2)+'\n');assert all(r['pass'] for r in report),report
