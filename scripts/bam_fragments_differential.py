#!/usr/bin/env python3
"""Bounded BAM fragment identification, original per-RG classification and strict guards."""
import pathlib,json,hashlib,subprocess,struct
from bam_fixtures import header,record,bgzf,block
R=pathlib.Path(__file__).resolve().parents[1];W=R/'tests/work/bam-fragments';W.mkdir(parents=True,exist_ok=True)
J=R/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar';assert hashlib.sha256(J.read_bytes()).hexdigest()==json.loads((R/'docs/upstream-lock.json').read_text())['local_jar_sha256']
def proc(cmd,data=None):return subprocess.run(list(map(str,cmd)),cwd=R,input=data,text=True,capture_output=True,timeout=240)
def run(cmd):
 p=proc(cmd)
 if p.returncode:raise RuntimeError(p.stderr[-3000:])
 return p.stdout
run(['java','-XX:-UsePerfData','-m','jdk.compiler/com.sun.tools.javac.Main','-proc:none','-cp',J,'-d',W,R/'tests/oracles/BamFragmentsProbe.java'])
b=run([R/'scripts/cargo-local','build','--release','--locked','--example','bam_fragments','--message-format=json']);binary=next(x['executable'] for x in map(json.loads,b.splitlines()) if x.get('executable'))
java=['java','-XX:-UsePerfData','-Xmx512m','-cp',f'{W}:{J}','org.broadinstitute.hellbender.utils.fragments.BamFragmentsProbe'];gatk=['java','-XX:-UsePerfData','-Xmx512m','-jar',J];py=R/'upstream/csi-oracle-venv/bin/python'
text='@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:syn\tLN:1000\n@RG\tID:r\tSM:sample\n@RG\tID:s\tSM:sample\n';h=header(text,(('syn',1000),))
def rec(pos=100,mate=110,role=1,name='pair',rg='r',extra=0,flags=None):
 f=(99 if role==1 else 147) if flags is None else flags
 d=bytearray(record(name=name,flag=f|extra,pos=pos,seq='A'*25,cigar=((25,0),),aux=b'' if rg is None else b'RGZ'+rg.encode()+b'\0'))
 struct.pack_into('<ii',d,24,0 if mate>=0 else -1,mate);return bytes(d)
a=rec();b=rec(110,100,2);same_rg_conflict=[a,rec(110,100,2,rg='s')]
cases={'overlap':([a,b],101,135),'one_base':([rec(mate=124),rec(124,100,2)],101,149),'equal_start':([rec(mate=100),rec(100,100,2)],101,125),'disjoint':([rec(mate=150),rec(150,100,2)],90,200),'orphan':([a],90,200),'mate_unmapped':([rec(mate=-1,extra=8)],90,200),'left_boundary':([a,b],101,105),'right_boundary':([a,b],126,135),'RG_collision':(same_rg_conflict,90,200),'filtered':([a,rec(extra=256),rec(extra=1024),rec(extra=2048),rec(extra=512),b],90,200)}
flows=0;indexes=0;rawdifference=False
for name,(records,start,end) in cases.items():
 for split in [False,True]:
  folder=W/f'{name}-{split}';folder.mkdir(exist_ok=True);bam=folder/'reads.bam';bam.write_bytes(bgzf(h+b''.join(records),31 if split else 60000));args=[bam,'syn',start,end]
  expected=run(java+args);actual=run([binary]+args);assert actual==expected,(name,actual,expected)
  if name=='RG_collision':assert run(java+args+['raw'])!=actual;rawdifference=True
  for index in ['bai','csi']:
   side=pathlib.Path(str(bam)+'.'+index)
   if index=='bai':run(gatk+['BuildBamIndex','-I',bam,'-O',side])
   else:run([py,'-c','import pysam,sys;assert pysam.__version__=="0.23.3";pysam.index("-c",sys.argv[1])',bam])
   assert run([binary]+args+['--indexed-audit'])==actual;indexes+=1;side.unlink()
  flows+=1
bad={'third_primary':h+a+a+b,'same_role':h+a+rec(110,100,1),'nonreciprocal':h+a+rec(110,99,2),'orientation':h+a+rec(110,100,2,flags=131),'unknown_RG':h+rec(rg='unknown'),'missing_RG':h+rec(rg=None),'roles':h+rec(flags=193),'unpaired':h+rec(flags=0),'unsorted':h+b+a,'duplicate_RG_header':header(text+'@RG\tID:r\tSM:sample\n',(('syn',1000),))+a}
folder=W/'failure';folder.mkdir(exist_ok=True);bam=folder/'reads.bam';failures=0
for name,data in bad.items():
 bam.write_bytes(bgzf(data));before=bam.read_bytes();p=proc([binary,bam,'syn',101,135]);assert p.returncode==2 and not p.stdout,(name,p);assert bam.read_bytes()==before;failures+=1
bam.write_bytes(bgzf(h+a+b)+block(b'\x01\x02'));p=proc([binary,bam,'syn',101,135]);assert p.returncode==2 and not p.stdout;failures+=1
# Stale index omission must not become an apparently valid singleton.
bam.write_bytes(bgzf(h+a+b));U=lambda n:struct.pack('<I',n)
for kind,data in [('bai',b'BAI\1'+U(1)+U(0)+U(0)),('csi',b'CSI\1'+U(14)+U(5)+U(0)+U(1)+U(0))]:
 side=pathlib.Path(str(bam)+'.'+kind);side.write_bytes(data);p=proc([binary,bam,'syn',101,135,'--indexed-audit']);assert p.returncode==2 and not p.stdout and 'disagrees with full scan' in p.stderr;side.unlink();failures+=1
summary={'stage':81,'original_per_RG_fragment_profiles':flows,'BAI_CSI_scan_profiles':indexes,'raw_original_cross_RG_difference_verified':rawdifference,'strict_guard_and_late_failure_cases':failures,'scope':'one-contig sorted BAM, explicit primary mapped paired filtering and RG partitioning; strict identity guards; singleton may mean interval-excluded mate; no caller integration'}
(R/'docs/bam-fragments-results.json').write_text(json.dumps(summary,indent=2)+'\n');print(json.dumps(summary,indent=2))
