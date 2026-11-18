#!/usr/bin/env python3
"""Distinguish raw and BGZF CSI from unsupported ordinary gzip packaging."""
import gzip,hashlib,json,pathlib,shutil,subprocess
from bam_fixtures import bgzf
root=pathlib.Path(__file__).resolve().parents[1];work=root/'tests/work/csi-container';work.mkdir(parents=True,exist_ok=True)
source0=root/'tests/work/csi/small_m10.bam';encoded=pathlib.Path(str(source0)+'.csi').read_bytes();raw=gzip.decompress(encoded)
jar=root/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar';assert hashlib.file_digest(jar.open('rb'),'sha256').hexdigest()==json.loads((root/'docs/upstream-lock.json').read_text())['local_jar_sha256'];java=['java','-XX:-UsePerfData','-jar',str(jar)]
b=subprocess.run([str(root/'scripts/cargo-local'),'build','--locked','--message-format=json'],capture_output=True,text=True,check=True);binary=next(json.loads(l)['executable'] for l in b.stdout.splitlines() if json.loads(l).get('executable'));report=[]
for name,data in [('raw',raw),('bgzf',encoded),('ordinary_gzip',gzip.compress(raw,mtime=0)),('compressed_bai',bgzf((root/'tests/work/bai/small_blocks.bam.bai').read_bytes()))]:
 source=work/(name+'.bam');shutil.copyfile(source0,source);pathlib.Path(str(source)+('.bai' if name=='compressed_bai' else '.csi')).write_bytes(data);rows=[]
 for engine,cmd in [('gatk',java),('rust',[binary])]:
  out=work/(name+'.'+engine);out.write_bytes(b'old\n');r=subprocess.run(cmd+['CountReads','-I',str(source),'-L','chr1','-O',str(out)],capture_output=True,timeout=90);(work/(name+'.'+engine+'.stderr')).write_bytes(r.stderr);rows.append(dict(engine=engine,exit=r.returncode,stdout=r.stdout.decode(),output=out.read_text()))
 good=all(r['exit']!=0 and r['output']=='old\n' and not r['stdout'] for r in rows) if name in ['ordinary_gzip','compressed_bai'] else all(r['exit']==0 and r['output']=='7' and r['stdout']=='Tool returned:\n7\n' for r in rows)
 report.append(dict(case=name,results=rows,classification='rejected_error_code_difference' if name in ['ordinary_gzip','compressed_bai'] else 'exact',**{'pass':good}));print(name,rows,flush=True)
(root/'docs/csi-container-results.json').write_text(json.dumps(report,indent=2)+'\n');assert all(r['pass'] for r in report),report
