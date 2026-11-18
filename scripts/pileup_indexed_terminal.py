#!/usr/bin/env python3
"""Lock the existing strict terminal-deletion limitation for indexed traversal."""
import hashlib,json,pathlib,subprocess
from bam_fixtures import header,bgzf,record,TEXT
root=pathlib.Path(__file__).resolve().parents[1];work=root/'tests/work/pileup-indexed-terminal';work.mkdir(parents=True,exist_ok=True)
jar=root/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar';assert hashlib.file_digest(jar.open('rb'),'sha256').hexdigest()==json.loads((root/'docs/upstream-lock.json').read_text())['local_jar_sha256'];java=['java','-XX:-UsePerfData','-jar',str(jar)]
b=subprocess.run([str(root/'scripts/cargo-local'),'build','--locked','--message-format=json'],capture_output=True,text=True,check=True);binary=next(json.loads(l)['executable'] for l in b.stdout.splitlines() if json.loads(l).get('executable'));report=[]
for kind,cigar,expected in [('leading',((2,2),(4,0)),[2,2,2,0]),('trailing',((4,0),(2,2)),[0,0,2,0])]:
 source=work/(kind+'.bam');source.write_bytes(bgzf(header(TEXT.replace('SO:unsorted','SO:coordinate'))+record(cigar=cigar)));subprocess.run([str(root/'upstream/csi-oracle-venv/bin/python'),'-c','import pysam,sys;assert pysam.__version__=="0.23.3";pysam.index("-c",sys.argv[1])',str(source)],check=True,capture_output=True)
 for i,region in enumerate(['chr1:11-12','chr1:13-14','chr1:15-16','chr1:20-20']):
  rows=[];rust_code=0 if i==3 else 2
  for engine,cmd in [('gatk',java),('rust',[binary])]:
   out=work/(kind+str(i)+'.'+engine);out.unlink(missing_ok=True);r=subprocess.run(cmd+['Pileup','-I',str(source),'-O',str(out),'-L',region],capture_output=True,timeout=90);(work/(kind+str(i)+'.'+engine+'.stderr')).write_bytes(r.stderr);rows.append(dict(engine=engine,exit=r.returncode,stdout=r.stdout.decode(),output=out.read_text() if out.exists() else None))
  protected=None
  if rust_code:
   out=work/(kind+str(i)+'.protected');out.write_bytes(b'old\n');r=subprocess.run([binary,'Pileup','-I',str(source),'-O',str(out),'-L',region],capture_output=True);protected=r.returncode==2 and out.read_bytes()==b'old\n'
  expected_text=('chr1 11 N A ? \nchr1 12 N C ? \n' if i==0 else 'chr1 13 N G ? \nchr1 14 N T ? \n') if kind=='trailing' and i<2 else ''
  good=rows[0]['exit']==expected[i] and rows[0]['output']==expected_text and rows[1]['exit']==rust_code and rows[1]['output']==(None if rust_code else '') and all(not r['stdout'] for r in rows) and (protected is None or protected)
  classification='strict_unsupported_terminal_deletion' if expected[i]!=rust_code else ('protected_error_output_difference' if rust_code else 'exact')
  report.append(dict(case=kind+'_'+region,results=rows,output_preserved=protected,classification=classification,**{'pass':good}));print(kind,region,good,flush=True)
(root/'docs/pileup-indexed-terminal-results.json').write_text(json.dumps(report,indent=2)+'\n');assert all(r['pass'] for r in report),report
