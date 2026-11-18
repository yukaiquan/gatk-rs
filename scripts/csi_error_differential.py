#!/usr/bin/env python3
"""Observe upstream corrupt-CSI failures separately from stricter Rust validation."""
import hashlib,json,pathlib,subprocess
root=pathlib.Path(__file__).resolve().parents[1];work=root/'tests/work/csi-errors';work.mkdir(parents=True,exist_ok=True)
jar=root/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar';assert hashlib.file_digest(jar.open('rb'),'sha256').hexdigest()==json.loads((root/'docs/upstream-lock.json').read_text())['local_jar_sha256'];java=['java','-XX:-UsePerfData','-jar',str(jar)]
b=subprocess.run([str(root/'scripts/cargo-local'),'build','--locked','--message-format=json'],capture_output=True,text=True,check=True);binary=next(json.loads(l)['executable'] for l in b.stdout.splitlines() if json.loads(l).get('executable'));report=[]
for name in ['magic','negative_shift','depth_bomb','compressed_midblock','gzip_corrupt','ordinary_gzip']:
 source=root/('tests/work/csi-safety/'+name+'.bam');rows=[]
 for engine,cmd in [('gatk',java),('rust',[binary])]:
  out=work/(name+'.'+engine);out.write_bytes(b'old\n');r=subprocess.run(cmd+['CountReads','-I',str(source),'-L','chr1','-O',str(out)],capture_output=True,timeout=90);(work/(name+'.'+engine+'.stderr')).write_bytes(r.stderr);rows.append(dict(engine=engine,exit=r.returncode,stdout=r.stdout.decode(),output=out.read_text(),output_preserved=out.read_bytes()==b'old\n'))
 if name=='compressed_midblock':
  # The untouched BAM/index baseline counts seven chr1 reads. GATK silently
  # drops three with this invalid compressed address; Rust rejects it instead.
  good=rows[0]['exit']==0 and rows[0]['stdout']=='Tool returned:\n4\n' and rows[0]['output']=='4' and rows[1]['exit']==2 and rows[1]['output_preserved'] and not rows[1]['stdout']
  classification='stricter_invalid_offset_rejection_upstream_undercount'
 else:
  good=rows[0]['exit']==3 and rows[1]['exit']==2 and all(r['output_preserved'] and not r['stdout'] for r in rows)
  classification='different_error_code'
 row=dict(case=name,results=rows,classification=classification,**{'pass':good})
 if name=='compressed_midblock':row['valid_index_count']=7
 report.append(row);print(name,rows,flush=True)
(root/'docs/csi-error-differential-results.json').write_text(json.dumps(report,indent=2)+'\n');assert all(r['pass'] for r in report),report
