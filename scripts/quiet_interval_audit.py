#!/usr/bin/env python3
"""Local short indels in overlapping padded regions; independent fixed-GATK audit."""
import pathlib,json,subprocess,os,hashlib,random,collections
from bam_fixtures import header,record,bgzf
from fasta_fixtures import write_reference
R=pathlib.Path(__file__).resolve().parents[1];W=R/'tests/work/quiet-interval';W.mkdir(parents=True,exist_ok=True)
J=R/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar'
assert hashlib.sha256(J.read_bytes()).hexdigest()==json.loads((R/'docs/upstream-lock.json').read_text())['local_jar_sha256']
def proc(cmd,env=None):return subprocess.run(list(map(str,cmd)),cwd=R,capture_output=True,text=True,timeout=240,env=env)
def run(cmd):
 p=proc(cmd);assert p.returncode==0,p.stderr[-4000:];return p.stdout
b=run([R/'scripts/cargo-local','test','--release','--locked','--test','bam_ownership_audit','--no-run','--message-format=json'])
binary=next(x['executable'] for x in map(json.loads,b.splitlines()) if x.get('executable') and x['target']['name']=='bam_ownership_audit')
gatk=['java','-XX:-UsePerfData','-Xmx512m','-jar',J]
controlled=['--pair-hmm-implementation','EXACT','--pcr-indel-model','NONE','--kmer-size','15','--smith-waterman','JAVA','--native-pair-hmm-threads','1']
rng=random.Random(470094);genome=''.join(rng.choice('ACGT') for _ in range(1000))
base_genome=genome
h=header('@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:1000\n@RG\tID:r\tSM:sample_A\tPL:ILLUMINA\n')
def decode(path):
 out={}
 for line in path.read_text().splitlines():
  if line.startswith('#'):continue
  f=line.split('\t');key=tuple(f[i] for i in [0,1,3,4]);assert key not in out
  out[key]={k:v for k,v in zip(f[8].split(':'),f[9].split(':')) if k in ['GT','PL','GQ','AD']}
 return out
def native(folder,model):
 out=folder/f'native-{model}.vcf';trace=folder/f'native-{model}.tsv';out.unlink(missing_ok=True);trace.unlink(missing_ok=True)
 env=dict(os.environ,PATH='',GATK_RS_OWNERSHIP_QUIET_INTERVAL='1',GATK_RS_OWNERSHIP_DISJOINT_CLIP='1',GATK_RS_OWNERSHIP_BAM=str(folder/'reads.bam'),GATK_RS_OWNERSHIP_FASTA=str(folder/'ref.fa'),GATK_RS_OWNERSHIP_MODEL=model,GATK_RS_OWNERSHIP_OUTPUT=str(out),GATK_RS_OWNERSHIP_TRACE=str(trace))
 p=proc([binary,'--ignored','--exact','audit','--nocapture'],env)
 if p.returncode:assert not out.exists() and not trace.exists()
 return p,out,trace
def fixture(name,sites,spans,n=5,change=None,gap=None):
 global genome
 genome=base_genome
 if name=='repeat_shift':genome=genome[:400]+'A'*50+genome[450:]
 folder=W/name;folder.mkdir(exist_ok=True);write_reference(folder/'ref.fa',[('chr1',genome)]);rows=[]
 for a,z in spans:
  for allele in range(2):
   for j in range(n):
    seq=list(genome[a:z])
    if allele:
     for pos in sites:
      if a<pos<=z:seq[pos-a-1]='ACGT'[('ACGT'.index(seq[pos-a-1])+1)%4]
    cig=((z-a,0),)
    if allele and gap and a<gap[1]<z:
     op,cut,size=gap;offset=cut-a
     if op=='I':
      ins=('A' if name=='repeat_shift' else next(b for b in 'ACGT' if b not in genome[cut-1:cut+1]))*size
      seq=seq[:offset]+list(ins)+seq[offset:];cig=((offset,0),(size,1),(z-cut,0))
     else:seq=seq[:offset]+seq[offset+size:];cig=((offset,0),(size,2),(z-cut-size,0))
    rows.append({'name':f'r{len(rows):03}','pos':a,'seq':''.join(seq),'cigar':cig,'qual':bytes([40]*len(seq))})
 rows.sort(key=lambda r:(r['pos'],r['name']))
 if change:change(rows)
 payload=bgzf(h+b''.join(record(**r) for r in rows),31)
 if name=='late_crc':
  data=bytearray(payload);at=0;blocks=[]
  while at<len(data):nbytes=int.from_bytes(data[at+16:at+18],'little')+1;blocks.append((at,nbytes));at+=nbytes
  at,nbytes=blocks[-2];data[at+nbytes-8]^=1;payload=bytes(data)
 if name=='late_truncation':payload=payload[:-35]
 (folder/'reads.bam').write_bytes(payload)
 return folder

import shutil
py=R/'upstream/csi-oracle-venv/bin/python'
def index(folder,kind):
 for suffix in ['bai','csi']: pathlib.Path(str(folder/'reads.bam')+'.'+suffix).unlink(missing_ok=True)
 run([py,'-c','import pysam,sys;assert pysam.__version__=="0.23.3";pysam.index(*((["-c"] if sys.argv[2]=="csi" else [])+[sys.argv[1]]))',folder/'reads.bam',kind])
def call(folder,model,kind,intervals,label):
 out=folder/(label+'.vcf');trace=folder/(label+'.tsv');out.unlink(missing_ok=True);trace.unlink(missing_ok=True)
 env=dict(os.environ,PATH='',GATK_RS_OWNERSHIP_QUIET_INTERVAL='1',GATK_RS_OWNERSHIP_DISJOINT_CLIP='1',GATK_RS_OWNERSHIP_BAM=str(folder/'reads.bam'),GATK_RS_OWNERSHIP_FASTA=str(folder/'ref.fa'),GATK_RS_OWNERSHIP_MODEL=model,GATK_RS_OWNERSHIP_OUTPUT=str(out),GATK_RS_OWNERSHIP_TRACE=str(trace))
 for k in ['GATK_RS_OWNERSHIP_INDEXED','GATK_RS_OWNERSHIP_INTERVALS']:env.pop(k,None)
 if kind!='scan':env['GATK_RS_OWNERSHIP_INDEXED']='1'
 if intervals:env['GATK_RS_OWNERSHIP_INTERVALS']=';'.join(intervals)
 p=proc([binary,'--ignored','--exact','audit','--nocapture'],env)
 if p.returncode:assert not out.exists() and not trace.exists()
 return p,out,trace

def canonical(trace,lo,hi):
 rows=[x.split('\t') for x in trace.read_text().splitlines()]
 regions=[tuple(x[1:5]) for x in rows if x[0]=='REGION']
 out=[]
 for x in rows:
  if x[0] in ['DOMAIN','INDEX_AUDIT']:continue
  if x[0]=='REGION':
   if x[5]=='1':out.append(tuple(x))
   continue
  if x[0]=='ACTIVITY':
   if lo<=int(x[1])<=hi:out.append(tuple(x))
   continue
  if x[0] in ['WINDOW','HAP','ATTACH','READ','MERGE','OWN']:
   x[1]=str(regions[int(x[1])])
   if x[0]=='OWN':x[2]=str(regions[int(x[2])])
  out.append(tuple(x))
 return out
profiles=[];negative=[]
for name,sites,spans,gap,lo,hi in [('insertion',[651],[(385,736),(405,716)],('I',450,1),385,736),('deletion',[651],[(385,736),(405,716)],('D',450,1),385,736),('left_snp',[251],[(185,536),(205,516)],('I',450,1),185,536)]:
 root=fixture(name,sites,spans,gap=gap);mid=(lo+hi)//2
 modes=[('whole',None),('single',[f'chr1:{lo}-{hi}']),('overlap',[f'chr1:{lo}-{mid+40}',f'chr1:{mid-40}-{hi}']),('adjacent_union',[f'chr1:{lo}-{mid}',f'chr1:{mid+1}-{hi}'])]
 for kind in ['bai','csi']:
  folder=root/kind;folder.mkdir(exist_ok=True)
  for f in root.iterdir():
   if f.name in ['reads.bam','ref.fa','ref.fa.fai','ref.dict']:shutil.copyfile(f,folder/f.name)
  index(folder,kind)
  for mode,args,model in [('default',[],'CONSERVATIVE'),('controlled',controlled,'NONE')]:
   p,base,bt=call(folder,model,'scan',None,'baseline-'+mode);assert not p.returncode,p.stderr
   baseline=decode(base);assert len(baseline)==2
   for label,ivs in modes:
    for access in ['scan',kind]:
     p,out,tr=call(folder,model,access,ivs,f'native-{mode}-{label}-{access}');assert not p.returncode,p.stderr
     assert decode(out)==baseline,(name,kind,mode,label)
     assert canonical(tr,lo,hi)==canonical(bt,lo,hi),(name,kind,mode,label,'trace')
     if ivs:assert f'DOMAIN\t{lo}\t{hi}\tquiet_guard_51' in tr.read_text()
    original=folder/f'original-{mode}-{label}.vcf';igv=original.with_suffix('.igv');extra=[]
    for iv in ivs or []:extra+=['-L',iv]
    run(gatk+['HaplotypeCaller','-R',folder/'ref.fa','-I',folder/'reads.bam','-O',original,'--assembly-region-out',igv]+args+extra)
    assert decode(original)==baseline,(name,kind,mode,label,'original fields')
    cores=[]
    for line in igv.read_text().splitlines()[2:]:
     _,a,z,feature,state=line.split('\t')
     if feature.startswith('size=') and float(state)>0:cores.append([int(a)+1,int(z)])
    nc=[[int(x.split('\t')[1]),int(x.split('\t')[2])] for x in tr.read_text().splitlines() if x.startswith('REGION') and x.split('\t')[5]=='1']
    assert cores==nc,(cores,nc)
    profiles.append(dict(case=name,index=kind,configuration=mode,interval_mode=label,intervals=ivs,cores=cores,target_fields_exact=True,native_active_trace_exact=True,records=[dict(site=list(k),fields=v) for k,v in baseline.items()]))
   for label,ivs in [('split_left',[f'chr1:{lo}-{mid}']),('split_right',[f'chr1:{mid+1}-{hi}']),('disjoint',[f'chr1:{lo}-{mid-10}',f'chr1:{mid+10}-{hi}'])]:
    p,out,tr=call(folder,model,kind,ivs,f'negative-{mode}-{label}');assert p.returncode
    negative.append(dict(case=name,index=kind,configuration=mode,interval_mode=label,no_output=True,reason=p.stderr.split('Err` value: ')[-1].split('\n')[0]))
  print(name,kind,'passed',flush=True)
result=dict(stage=100,profiles=profiles,negative_checks=negative,public_command_enabled=False,scope='one contiguous quiet domain containing all retained evidence; no independent partition support')
(R/'docs/quiet-interval-results.json').write_text(json.dumps(result,indent=2)+'\n')
print('passed',len(profiles),'original commands',len(negative),'refusals',flush=True)
