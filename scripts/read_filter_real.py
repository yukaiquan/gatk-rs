#!/usr/bin/env python3
"""Filtered full real BAM counts and the documented real single-sample pileup."""
import hashlib,json,pathlib,shutil,subprocess
root=pathlib.Path(__file__).resolve().parents[1];work=root/'tests/work/read-filter-real';work.mkdir(parents=True,exist_ok=True)
meta=json.loads((root/'docs/pileup-real-source.json').read_text());original=root/meta['local_path'];assert hashlib.sha256(original.read_bytes()).hexdigest()==meta['sha256'];assert json.loads((root/'docs/pileup-real-results.json').read_text())['selected_reads']==6
jar=root/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar';assert hashlib.file_digest(jar.open('rb'),'sha256').hexdigest()==json.loads((root/'docs/upstream-lock.json').read_text())['local_jar_sha256'];java=['java','-XX:-UsePerfData','-jar',str(jar)]
b=subprocess.run([str(root/'scripts/cargo-local'),'build','--locked','--message-format=json'],capture_output=True,text=True,check=True);binary=next(json.loads(l)['executable'] for l in b.stdout.splitlines() if json.loads(l).get('executable'))
profiles=[('available',['-RF','MappingQualityAvailableReadFilter']),('mq20',['-RF','MappingQualityReadFilter','--minimum-mapping-quality','20']),('length50',['-RF','ReadLengthReadFilter','--max-read-length','50']),('combined',['-RF','MappingQualityReadFilter','-RF','ReadLengthReadFilter','--minimum-mapping-quality','20','--min-read-length','100','--max-read-length','151'])];report=[]
for tool,source0 in [('CountReads',original),('Pileup',root/'tests/work/pileup-real/single.bam')]:
 for mode in ['sequential','bai','csi']:
  source=work/(tool+'.'+mode+'.bam');shutil.copyfile(source0,source)
  if mode!='sequential':
   cmd=java+['BuildBamIndex','-I',str(source),'-O',str(source)+'.bai'] if mode=='bai' else [str(root/'upstream/csi-oracle-venv/bin/python'),'-c','import pysam,sys;assert pysam.__version__=="0.23.3";pysam.index("-c",sys.argv[1])',str(source)]
   r=subprocess.run(cmd,capture_output=True,timeout=90);assert r.returncode==0,r.stderr
  for name,filters in profiles:
   case=tool+'_'+mode+'_'+name;rows=[];args=filters+([] if mode=='sequential' else ['-L','chr1:1-150','-L','chr1:100-1000'])
   for engine,cmd in [('gatk',java),('rust',[binary])]:
    out=work/(case+'.'+engine);out.unlink(missing_ok=True);r=subprocess.run(cmd+[tool,'-I',str(source),'-O',str(out)]+args,capture_output=True,timeout=90);(work/(case+'.'+engine+'.stderr')).write_bytes(r.stderr);data=out.read_bytes() if out.exists() else None;rows.append(dict(engine=engine,exit=r.returncode,stdout=r.stdout.decode(),bytes=len(data) if data is not None else None,sha256=hashlib.sha256(data).hexdigest() if data is not None else None))
   good=all(r['exit']==0 and r['bytes'] is not None for r in rows) and rows[0]['stdout']==rows[1]['stdout'] and rows[0]['sha256']==rows[1]['sha256'];report.append(dict(case=case,results=rows,**{'pass':good}));print(case,good,flush=True)
(root/'docs/read-filter-real-results.json').write_text(json.dumps(dict(source_sha256=meta['sha256'],scope='Full original 20-read BAM for CountReads; existing GATK-derived six-read single-sample subset for Pileup; no genomic data redistribution',cases=report),indent=2)+'\n');assert all(r['pass'] for r in report),report
