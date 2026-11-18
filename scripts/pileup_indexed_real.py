#!/usr/bin/env python3
"""Indexed queries on the documented single-sample real-BAM derivation."""
import hashlib,json,pathlib,shutil,subprocess
root=pathlib.Path(__file__).resolve().parents[1];work=root/'tests/work/pileup-indexed-real';work.mkdir(parents=True,exist_ok=True)
meta=json.loads((root/'docs/pileup-real-source.json').read_text());assert hashlib.sha256((root/meta['local_path']).read_bytes()).hexdigest()==meta['sha256'];derivation=json.loads((root/'docs/pileup-real-results.json').read_text());assert derivation['pass'] and derivation['selected_reads']==6
jar=root/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar';assert hashlib.file_digest(jar.open('rb'),'sha256').hexdigest()==json.loads((root/'docs/upstream-lock.json').read_text())['local_jar_sha256'];java=['java','-XX:-UsePerfData','-jar',str(jar)]
b=subprocess.run([str(root/'scripts/cargo-local'),'build','--locked','--message-format=json'],capture_output=True,text=True,check=True);binary=next(json.loads(l)['executable'] for l in b.stdout.splitlines() if json.loads(l).get('executable'));report=[]
for kind in ['bai','csi']:
 source=work/(kind+'.bam');shutil.copyfile(root/'tests/work/pileup-real/single.bam',source)
 cmd=java+['BuildBamIndex','-I',str(source),'-O',str(source)+'.bai'] if kind=='bai' else [str(root/'upstream/csi-oracle-venv/bin/python'),'-c','import pysam,sys;assert pysam.__version__=="0.23.3";pysam.index("-c",sys.argv[1])',str(source)]
 r=subprocess.run(cmd,capture_output=True,timeout=90);assert r.returncode==0,r.stderr
 for name,regions in [('whole',['chr1']),('point',['chr1:100-100']),('clipped',['chr1:1-20']),('overlap',['chr1:1-100','chr1:50-150']),('disjoint',['chr1:1-10','chr1:90-100']),('empty',['chrM']),('duplicate',['chr1:100-100']*2)]:
  rows=[];args=[x for region in regions for x in ['-L',region]]
  for engine,cmd in [('gatk',java),('rust',[binary])]:
   out=work/(kind+'.'+name+'.'+engine);out.unlink(missing_ok=True);r=subprocess.run(cmd+['Pileup','-I',str(source),'-O',str(out)]+args,capture_output=True,timeout=90);(work/(kind+'.'+name+'.'+engine+'.stderr')).write_bytes(r.stderr);data=out.read_bytes() if out.exists() else None;rows.append(dict(engine=engine,exit=r.returncode,stdout=r.stdout.decode(),bytes=len(data) if data is not None else None,lines=data.count(b'\n') if data is not None else None,sha256=hashlib.sha256(data).hexdigest() if data is not None else None))
  good=all(x['exit']==0 and not x['stdout'] and x['bytes'] is not None for x in rows) and rows[0]['sha256']==rows[1]['sha256'];report.append(dict(case=kind+'_'+name,results=rows,**{'pass':good}));print(kind,name,good,flush=True)
(root/'docs/pileup-indexed-real-results.json').write_text(json.dumps(dict(source_sha256=meta['sha256'],selected_reads=6,derivation='Same GATK-converted single-sample subset documented by pileup_real_differential.py; genomic input/output remain ignored',cases=report),indent=2)+'\n');assert all(x['pass'] for x in report),report
