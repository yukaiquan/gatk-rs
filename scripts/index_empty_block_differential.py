#!/usr/bin/env python3
"""BAI/CSI ends after empty members must not decode an excluded corrupt block."""
import gzip,hashlib,json,pathlib,struct,subprocess
from bam_fixtures import header,block,record,bgzf
root=pathlib.Path(__file__).resolve().parents[1];work=root/'tests/work/index-empty-block';work.mkdir(parents=True,exist_ok=True)
jar=root/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar';assert hashlib.file_digest(jar.open('rb'),'sha256').hexdigest()==json.loads((root/'docs/upstream-lock.json').read_text())['local_jar_sha256'];java=['java','-XX:-UsePerfData','-jar',str(jar)]
b=subprocess.run([str(root/'scripts/cargo-local'),'build','--locked','--message-format=json'],capture_output=True,text=True,check=True);binary=next(json.loads(l)['executable'] for l in b.stdout.splitlines() if json.loads(l).get('executable'));report=[];safety=[]
h=header('@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:1000\n@SQ\tSN:chr2\tLN:1000\n@RG\tID:r\tSM:s\n',[('chr1',1000),('chr2',1000)])
for kind in ['bai','csi']:
 for empties in [1,3]:
  name=f'{kind}_{empties}';source=work/(name+'.bam');blocks=[block(h),block(record())]+[block(b'')]*empties+[block(record(ref=1)),block(b'')];original=b''.join(blocks);source.write_bytes(original);index=pathlib.Path(str(source)+'.'+kind)
  if kind=='bai':cmd=java+['BuildBamIndex','-I',str(source),'-O',str(index)]
  else:cmd=[str(root/'upstream/csi-oracle-venv/bin/python'),'-c','import pysam,sys;assert pysam.__version__=="0.23.3";pysam.index("-c",sys.argv[1])',str(source)]
  r=subprocess.run(cmd,capture_output=True,timeout=90);assert r.returncode==0,r.stderr
  data=bytearray(gzip.decompress(index.read_bytes()) if kind=='csi' else index.read_bytes());p=20 if kind=='csi' else 8;nb=struct.unpack_from('<I',data,p)[0];p+=4;depth=struct.unpack_from('<I',data,8)[0] if kind=='csi' else 5;limit=((1<<(3*(depth+1)))-1)//7;ends=[]
  for _ in range(nb):
   bin=struct.unpack_from('<I',data,p)[0];nc=struct.unpack_from('<I',data,p+(12 if kind=='csi' else 4))[0];p+=16 if kind=='csi' else 8
   for i in range(nc):
    if bin!=limit+1 or i==0:ends.append(p+8)
    p+=16
  # Legitimate chunks may include empty members. Extend only reference one's
  # exclusive ends to the next data member without including its first byte.
  end=sum(map(len,blocks[:-2]))<<16
  for at in ends:struct.pack_into('<Q',data,at,end)
  index.write_bytes(bgzf(data) if kind=='csi' else data)
  for corrupt in [False,True]:
   payload=bytearray(blocks[-2]);
   if corrupt:payload[18]^=255
   source.write_bytes(b''.join(blocks[:-2])+payload+blocks[-1]);case=name+('_corrupt_next' if corrupt else '_valid');rows=[]
   for engine,cmd in [('gatk',java),('rust',[binary])]:
    out=work/(case+'.'+engine);out.write_bytes(b'old\n');r=subprocess.run(cmd+['CountReads','-I',str(source),'-L','chr1:11-11','-O',str(out)],capture_output=True,timeout=90);(work/(case+'.'+engine+'.stderr')).write_bytes(r.stderr);rows.append(dict(engine=engine,exit=r.returncode,stdout=r.stdout.decode(),output=out.read_text()))
   out=work/(case+'.whole');out.write_bytes(b'old\n');r=subprocess.run([binary,'CountReads','-I',str(source),'-O',str(out)],capture_output=True,timeout=30);whole=(r.returncode!=0 and out.read_bytes()==b'old\n') if corrupt else (r.returncode==0 and out.read_bytes()==b'2')
   good=all(x['exit']==0 and x['output']=='1' and x['stdout']=='Tool returned:\n1\n' for x in rows) and whole;report.append(dict(case=case,results=rows,whole_scan_correct=whole,**{'pass':good}));print(case,good,flush=True)
  if empties==3:
   # A fake compressed-block address inside an empty member must still fail.
   invalid=(len(blocks[0])+len(blocks[1])+1)<<16
   for at in ends:struct.pack_into('<Q',data,at,invalid)
   index.write_bytes(bgzf(data) if kind=='csi' else data);out=work/(name+'.protected');out.write_bytes(b'old\n');r=subprocess.run([binary,'CountReads','-I',str(source),'-L','chr1:11-11','-O',str(out)],capture_output=True,timeout=30);good=r.returncode!=0 and out.read_bytes()==b'old\n';safety.append(dict(case=kind+'_end_inside_empty_member',exit=r.returncode,output_preserved=out.read_bytes()==b'old\n',**{'pass':good}))
(root/'docs/index-empty-block-results.json').write_text(json.dumps(dict(cases=report,safety=safety),indent=2)+'\n');assert all(r['pass'] for r in report+safety),report+safety
