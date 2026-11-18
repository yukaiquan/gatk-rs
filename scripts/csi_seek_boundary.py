#!/usr/bin/env python3
"""An exclusive chunk end must not decode the next, unselected BGZF block."""
import pathlib,subprocess,hashlib,json,struct
from bam_fixtures import header,block,record
root=pathlib.Path(__file__).resolve().parents[1];work=root/'tests/work/csi-seek-boundary';work.mkdir(parents=True,exist_ok=True)
jar=root/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar';assert hashlib.file_digest(jar.open('rb'),'sha256').hexdigest()==json.loads((root/'docs/upstream-lock.json').read_text())['local_jar_sha256'];java=['java','-XX:-UsePerfData','-jar',str(jar)]
h=header('@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:1000\n@SQ\tSN:chr2\tLN:1000\n@RG\tID:r\tSM:s\n',[('chr1',1000),('chr2',1000)])
blocks=[block(h),block(record()),block(record(ref=1)),block(b'')];source=work/'input.bam';source.write_bytes(b''.join(blocks));r=subprocess.run([str(root/'upstream/csi-oracle-venv/bin/python'),'-c','import pysam,sys;assert pysam.__version__=="0.23.3";pysam.index("-c",sys.argv[1])',str(source)],capture_output=True,timeout=90);assert r.returncode==0,r.stderr
# Replace only the second-contig payload; lengths and the selected chunks stay unchanged.
bad=bytearray(blocks[2]);bad[18]^=255;source.write_bytes(blocks[0]+blocks[1]+bad+blocks[3])
b=subprocess.run([str(root/'scripts/cargo-local'),'build','--locked','--message-format=json'],capture_output=True,text=True,check=True);binary=next(json.loads(l)['executable'] for l in b.stdout.splitlines() if json.loads(l).get('executable'));rows=[]
for engine,cmd in [('gatk',java),('rust',[binary])]:
 out=work/(engine+'.out');out.unlink(missing_ok=True);r=subprocess.run(cmd+['CountReads','-I',str(source),'-L','chr1:11-11','-O',str(out)],capture_output=True,timeout=90);(work/(engine+'.stderr')).write_bytes(r.stderr);rows.append(dict(engine=engine,exit=r.returncode,stdout=r.stdout.decode(),output=out.read_text() if out.exists() else None))
good=all(r['exit']==0 and r['output']=='1' and r['stdout']=='Tool returned:\n1\n' for r in rows)
out=work/'whole.protected';out.write_bytes(b'old\n');r=subprocess.run([binary,'CountReads','-I',str(source),'-O',str(out)],capture_output=True);protected=r.returncode!=0 and out.read_bytes()==b'old\n';report=dict(results=rows,full_scan_rejects_corruption=protected,**{'pass':good and protected});(root/'docs/csi-seek-boundary-results.json').write_text(json.dumps(report,indent=2)+'\n');print(report);assert report['pass']
