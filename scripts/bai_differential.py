#!/usr/bin/env python3
"""GATK-created BAI over multi-block BAM with crossing records and bins."""
import concurrent.futures,hashlib,json,pathlib,struct,subprocess
from bam_fixtures import header,bgzf,record
root=pathlib.Path(__file__).resolve().parents[1];work=root/'tests/work/bai';work.mkdir(parents=True,exist_ok=True)
jar=root/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar';assert hashlib.file_digest(jar.open('rb'),'sha256').hexdigest()==json.loads((root/'docs/upstream-lock.json').read_text())['local_jar_sha256'];java=['java','-XX:-UsePerfData','-jar',str(jar)]
def make(**kw):
 r=bytearray(record(**kw));pos=kw.get('pos',10);cigar=kw.get('cigar',((4,0),));span=sum(n for n,op in cigar if op in [0,2,3,7,8]);end=pos+max(1,span)-1;bin=0
 if pos<0:bin=4680
 else:
  for shift,base in [(14,4681),(17,585),(20,73),(23,9),(26,1)]:
   if pos>>shift==end>>shift:bin=base+(pos>>shift);break
 r[14:16]=struct.pack('<H',bin)
 if kw.get('flag',0)&4:r[13]=0
 return bytes(r)
text='@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:100000\n@SQ\tSN:chr2\tLN:1000\n@RG\tID:r\tSM:sample\n'
raw=header(text,[('chr1',100000),('chr2',1000)])+b''.join([make(pos=0,seq='A'*10,cigar=((10,0),)),make(pos=100,seq='A'*20,cigar=((10,0),(100,2),(10,0))),make(pos=16000,seq='C'*1000,cigar=((1000,0),)),make(pos=17000),make(pos=17000),make(pos=40000,seq='G'*30000,cigar=((30000,0),)),make(pos=70000,flag=4,cigar=()),make(ref=1,pos=10),make(ref=-1,pos=-1,flag=4,cigar=())])
for kind,chunk in [('small_blocks',7000),('large_blocks',60000)]:
 source=work/(kind+'.bam');source.write_bytes(bgzf(raw,chunk));r=subprocess.run(java+['BuildBamIndex','-I',str(source),'-O',str(source)+'.bai'],capture_output=True,timeout=90);assert r.returncode==0,r.stderr
(work/'regions.bed').write_text('chr1\t40000\t40002\nchr1\t69998\t70000\nchr2\t10\t12\n')
b=subprocess.run([str(root/'scripts/cargo-local'),'build','--locked','--message-format=json'],capture_output=True,text=True,check=True);binary=next(json.loads(l)['executable'] for l in b.stdout.splitlines() if json.loads(l).get('executable'))
cases=[('first',['-L','chr1:1-1'],1),('deletion_overlap',['-L','chr1:150-150'],1),('window_cross',['-L','chr1:16384-16385'],1),('window_after',['-L','chr1:17001-17004'],2),('long_middle',['-L','chr1:50000-50000'],1),('long_both_ends',['-L','chr1:40001-40002','-L','chr1:69999-70000'],1),('overlap_union',['-L','chr1:1-17004','-L','chr1:16001-18000'],5),('duplicate',['-L','chr1:16384-16385','-L','chr1:16384-16385'],1),('whole',['-L','chr1'],7),('second',['-L','chr2'],1),('bed',['-L',str(work/'regions.bed')],2),('empty',['-L','chr1:90000-90001'],0),('placed_unmapped',['-L','chr1:70001-70001'],1),('reverse_order',['-L','chr2','-L','chr1:1-1'],2)]
def run(item):
 kind,c=item;name,args,expected=c;source=work/(kind+'.bam');rows=[]
 for engine,cmd in [('gatk',java),('rust',[binary])]:
  out=work/(kind+'.'+name+'.'+engine);out.unlink(missing_ok=True);r=subprocess.run(cmd+['CountReads','-I',str(source),'-O',str(out)]+args,capture_output=True,timeout=90);(work/(kind+'.'+name+'.'+engine+'.stderr')).write_bytes(r.stderr);rows.append(dict(engine=engine,exit=r.returncode,stdout=r.stdout.decode(),output=out.read_text() if out.exists() else None))
 good=all(r['exit']==0 and r['stdout']==f'Tool returned:\n{expected}\n' and r['output']==str(expected) for r in rows);print(kind,name,good,flush=True);return dict(case=kind+'_'+name,results=rows,**{'pass':good})
with concurrent.futures.ThreadPoolExecutor(max_workers=3) as pool:report=list(pool.map(run,[(kind,c) for kind in ['small_blocks','large_blocks'] for c in cases]))
(root/'docs/bai-differential-results.json').write_text(json.dumps(report,indent=2)+'\n');assert all(r['pass'] for r in report),report
