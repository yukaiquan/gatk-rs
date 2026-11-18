#!/usr/bin/env python3
"""Exercise BAM emitted by the pinned GATK/Picard converter, not only our encoder."""
import hashlib,json,pathlib,subprocess
from bam_fixtures import TEXT
root=pathlib.Path(__file__).resolve().parents[1];work=root/'tests/work/bam-converted';work.mkdir(parents=True,exist_ok=True)
jar=root/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar';assert hashlib.file_digest(jar.open('rb'),'sha256').hexdigest()==json.loads((root/'docs/upstream-lock.json').read_text())['local_jar_sha256']
java=['java','-XX:-UsePerfData','-jar',str(jar)]
sam=work/'input.sam';sam.write_text(TEXT+'read1\t0\tchr1\t11\t60\t4M\t*\t0\t0\tACGT\tIIII\tRG:Z:r\nread2\t4\t*\t0\t0\t*\t*\t0\t0\tACGT\tIIII\tRG:Z:r\n')
bam=work/'input.bam';r=subprocess.run(java+['SamFormatConverter','-I',str(sam),'-O',str(bam)],capture_output=True,timeout=90);assert r.returncode==0,r.stderr
b=subprocess.run([str(root/'scripts/cargo-local'),'build','--locked','--message-format=json'],capture_output=True,text=True,check=True);binary=next(json.loads(l)['executable'] for l in b.stdout.splitlines() if json.loads(l).get('executable'))
report=[]
for tool,expected in [('CountReads','2'),('GetSampleName','sample'),('CountReads',None)]:
 rows=[]
 for engine,cmd in [('gatk',java),('rust',[binary])]:
  out=work/(tool+'.'+engine);out.unlink(missing_ok=True);r=subprocess.run(cmd+[tool,'-I',str(bam)]+(['-O',str(out)] if expected is not None else []),capture_output=True,timeout=90);rows.append(dict(engine=engine,exit=r.returncode,output=out.read_text() if out.exists() else None,stdout=r.stdout.decode()))
 good=all(row['exit']==0 and row['output']==expected for row in rows) and rows[0]['stdout']==rows[1]['stdout'];assert good,rows;report.append(dict(tool=tool,output_requested=expected is not None,results=rows,**{'pass':good}));print(tool,good,flush=True)
(root/'docs/bam-converted-differential-results.json').write_text(json.dumps(report,indent=2)+'\n')
