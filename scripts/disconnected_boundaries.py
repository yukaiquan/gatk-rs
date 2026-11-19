#!/usr/bin/env python3
"""Bounded disconnected requests and explicit original whole-contig counterexamples."""
import pathlib,json,subprocess,os,hashlib,random,collections
from bam_fixtures import header,record,bgzf
from fasta_fixtures import write_reference
R=pathlib.Path(__file__).resolve().parents[1];W=R/'tests/work/disconnected';W.mkdir(parents=True,exist_ok=True)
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
 env=dict(os.environ,PATH='',GATK_RS_OWNERSHIP_QUIET_INTERVAL='1',GATK_RS_OWNERSHIP_PADDED_READS='1',GATK_RS_OWNERSHIP_DISCONNECTED='1',GATK_RS_OWNERSHIP_DISJOINT_CLIP='1',GATK_RS_OWNERSHIP_BAM=str(folder/'reads.bam'),GATK_RS_OWNERSHIP_FASTA=str(folder/'ref.fa'),GATK_RS_OWNERSHIP_MODEL=model,GATK_RS_OWNERSHIP_OUTPUT=str(out),GATK_RS_OWNERSHIP_TRACE=str(trace))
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
 env=dict(os.environ,PATH='',GATK_RS_OWNERSHIP_QUIET_INTERVAL='1',GATK_RS_OWNERSHIP_PADDED_READS='1',GATK_RS_OWNERSHIP_DISCONNECTED='1',GATK_RS_OWNERSHIP_DISJOINT_CLIP='1',GATK_RS_OWNERSHIP_BAM=str(folder/'reads.bam'),GATK_RS_OWNERSHIP_FASTA=str(folder/'ref.fa'),GATK_RS_OWNERSHIP_MODEL=model,GATK_RS_OWNERSHIP_OUTPUT=str(out),GATK_RS_OWNERSHIP_TRACE=str(trace))
 for k in ['GATK_RS_OWNERSHIP_INDEXED','GATK_RS_OWNERSHIP_INTERVALS']:env.pop(k,None)
 if kind!='scan':env['GATK_RS_OWNERSHIP_INDEXED']='1'
 if intervals:env['GATK_RS_OWNERSHIP_INTERVALS']=';'.join(intervals)
 p=proc([binary,'--ignored','--exact','audit','--nocapture'],env)
 if p.returncode:assert not out.exists() and not trace.exists()
 return p,out,trace




negative=[];observations=[]
requests=['chr1:101-350','chr1:651-900']
def bridge(rows):
 rows.append(dict(name='bridge',pos=430,seq=genome[430:570],cigar=((140,0),),qual=bytes([40]*140)));rows.sort(key=lambda r:(r['pos'],r['name']))
def duplicate(rows):rows[-1]['name']=rows[0]['name']
def partial_second(rows):
 rows.append(dict(name='second_partial',pos=700,seq=genome[700:730],cigar=((30,0),),qual=bytes([40]*30)));rows.sort(key=lambda r:(r['pos'],r['name']))
cases=[('second_partial',partial_second,requests,'short or partial-site evidence unsupported'),('bridge',bridge,requests,'read crosses disconnected evidence domains'),('duplicate',duplicate,requests,'duplicate read name'),('overlapping_padding',None,['chr1:101-450','chr1:601-900'],'overlapping disconnected evidence padding'),('active_endpoint',None,['chr1:201-350','chr1:651-900'],'zero-evidence smoothing guard'),('candidate_break',None,['chr1:101-250','chr1:651-900'],'out-of-domain event')]
for name,change,ivs,expect in cases:
 folder=fixture(name,[251],[(150,350),(170,330),(650,850),(670,830)],gap=('I',750,1),change=change)
 for access in ['scan','bai','csi']:
  if access!='scan':index(folder,access)
  for mode,args,model in [('default',[],'CONSERVATIVE'),('controlled',controlled,'NONE')]:
   p,out,tr=call(folder,model,access,ivs,f'negative-{access}-{model}');reason=p.stderr.split('Err` value: ')[-1].split('\n')[0]
   assert p.returncode and expect in reason,(name,access,reason)
   negative.append(dict(case=name,index=access,model=model,reason=reason,no_output_or_trace=True))
   if access=='bai' and name in ['bridge','overlapping_padding','candidate_break']:
    original=folder/f'original-{mode}-observation.vcf';igv=original.with_suffix('.igv')
    run(gatk+['HaplotypeCaller','-R',folder/'ref.fa','-I',folder/'reads.bam','-O',original,'--assembly-region-out',igv]+sum((['-L',v] for v in ivs),[])+args)
    calls=decode(original);cores=[]
    for line in igv.read_text().splitlines()[2:]:
     _,a,z,feature,state=line.split('\t')
     if feature.startswith('size=') and float(state)>0:cores.append([int(a)+1,int(z)])
    observations.append(dict(case=name,configuration=mode,intervals=ivs,original_cores=cores,original_records=[dict(site=list(k),fields=v) for k,v in calls.items()],native_refused=True,reason=reason,no_output_or_trace=True))
for kind in ['bai','csi']:
 source=W/'insertion'/kind
 for failure in ['missing','corrupt','stale_second_domain','ambiguous','damaged_bam','invalid_position']:
  folder=W/(kind+'-'+failure);folder.mkdir(exist_ok=True)
  for f in source.iterdir():
   if f.name in ['reads.bam','ref.fa','ref.fa.fai','ref.dict','reads.bam.'+kind]:shutil.copyfile(f,folder/f.name)
  side=pathlib.Path(str(folder/'reads.bam')+'.'+kind)
  for suffix in ['bai','csi']:
   p=pathlib.Path(str(folder/'reads.bam')+'.'+suffix)
   if p!=side:p.unlink(missing_ok=True)
  if failure=='missing':side.unlink()
  if failure=='corrupt':side.write_bytes(b'broken')
  if failure=='ambiguous':pathlib.Path(str(folder/'reads.bam')+('.csi' if kind=='bai' else '.bai')).write_bytes(side.read_bytes())
  if failure=='stale_second_domain':
   genome=''.join((folder/'ref.fa').read_text().splitlines()[1:]);data=(folder/'reads.bam').read_bytes();assert data[-28:]==bgzf(b'')
   new=record(name='z_second',pos=675,seq=genome[675:735],cigar=((60,0),),qual=bytes([40]*60))
   (folder/'reads.bam').write_bytes(data[:-28]+bgzf(new,31))
  if failure=='invalid_position':
   data=(folder/'reads.bam').read_bytes();new=record(name='z_invalid',pos=2147483647,seq='A'*40,cigar=((40,1),),qual=bytes([40]*40));(folder/'reads.bam').write_bytes(data[:-28]+bgzf(new,31))
  if failure=='damaged_bam':(folder/'reads.bam').write_bytes((folder/'reads.bam').read_bytes()[:-35])
  for model in ['CONSERVATIVE','NONE']:
   p,out,tr=call(folder,model,kind,requests,'negative-'+model);reason=p.stderr.split('Err` value: ')[-1].split('\n')[0];assert p.returncode
   assert 'attempt to add with overflow' not in p.stderr
   if failure=='stale_second_domain':assert 'query disagrees with full scan' in reason,reason
   negative.append(dict(case=failure,index=kind,model=model,reason=reason,no_output_or_trace=True))
(R/'docs/disconnected-boundaries.json').write_text(json.dumps(dict(stage=102,negative_checks=negative,original_observations=observations),indent=2)+'\n')
print('passed',len(negative),'refusals and',len(observations),'separate original boundary observations')
