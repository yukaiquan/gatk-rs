#!/usr/bin/env python3
"""Local short indels in overlapping padded regions; independent fixed-GATK audit."""
import pathlib,json,subprocess,os,hashlib,random,collections
from bam_fixtures import header,record,bgzf
from fasta_fixtures import write_reference
R=pathlib.Path(__file__).resolve().parents[1];W=R/'tests/work/caller-index';W.mkdir(parents=True,exist_ok=True)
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
 env=dict(os.environ,PATH='',GATK_RS_OWNERSHIP_DISJOINT_CLIP='1',GATK_RS_OWNERSHIP_BAM=str(folder/'reads.bam'),GATK_RS_OWNERSHIP_FASTA=str(folder/'ref.fa'),GATK_RS_OWNERSHIP_MODEL=model,GATK_RS_OWNERSHIP_OUTPUT=str(out),GATK_RS_OWNERSHIP_TRACE=str(trace))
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
 env=dict(os.environ,PATH='',GATK_RS_OWNERSHIP_DISJOINT_CLIP='1',GATK_RS_OWNERSHIP_BAM=str(folder/'reads.bam'),GATK_RS_OWNERSHIP_FASTA=str(folder/'ref.fa'),GATK_RS_OWNERSHIP_MODEL=model,GATK_RS_OWNERSHIP_OUTPUT=str(out),GATK_RS_OWNERSHIP_TRACE=str(trace))
 for k in ['GATK_RS_OWNERSHIP_INDEXED','GATK_RS_OWNERSHIP_INTERVALS']:env.pop(k,None)
 if kind!='scan':env['GATK_RS_OWNERSHIP_INDEXED']='1'
 if intervals:env['GATK_RS_OWNERSHIP_INTERVALS']=';'.join(intervals)
 p=proc([binary,'--ignored','--exact','audit','--nocapture'],env)
 if p.returncode:assert not out.exists() and not trace.exists()
 return p,out,trace
modes=[('whole',None),('explicit',['chr1:1-1000']),('overlap',['chr1:1-650','chr1:500-1000','chr1:1-650'])]
profiles=[];partial=[];negative=[]
for name,sites,spans,gap in [('insertion',[651],[(385,736),(405,716)],('I',450,1)),('deletion',[651],[(385,736),(405,716)],('D',450,1)),('left_snp',[251],[(185,536),(205,516)],('I',450,1))]:
 root=fixture(name,sites,spans,gap=gap)
 for kind in ['bai','csi']:
  folder=root/kind;folder.mkdir(exist_ok=True)
  for f in root.iterdir():
   if f.is_file() and f.name in ['reads.bam','ref.fa','ref.fa.fai','ref.dict']:shutil.copyfile(f,folder/f.name)
  index(folder,kind)
  for mode,args,model in [('default',[],'CONSERVATIVE'),('controlled',controlled,'NONE')]:
   p,base,bt=call(folder,model,'scan',None,'scan-'+mode);assert p.returncode==0,p.stderr
   baseline=decode(base);baseline_trace=bt.read_text();assert len(baseline)==2
   for label,intervals in modes:
    for access in ['scan',kind]:
     p,out,trace=call(folder,model,access,intervals,f'native-{mode}-{label}-{access}');assert p.returncode==0,p.stderr
     rows=trace.read_text().splitlines();audit=[x for x in rows if x.startswith('INDEX_AUDIT')]
     if access!='scan':assert len(audit)==1 and int(audit[0].split('\t')[1])==20
     clean='\n'.join(x for x in rows if not x.startswith('INDEX_AUDIT'))+'\n'
     assert decode(out)==baseline and clean==baseline_trace
    original=folder/f'original-{mode}-{label}.vcf';igv=folder/f'original-{mode}-{label}.igv'
    extra=[]
    for iv in intervals or []:extra+=['-L',iv]
    cmd=gatk+['HaplotypeCaller','-R',folder/'ref.fa','-I',folder/'reads.bam','-O',original,'--assembly-region-out',igv]+args+extra
    run(cmd);assert decode(original)==baseline,(name,kind,mode,label,decode(original),baseline)
    cores=[]
    for line in igv.read_text().splitlines()[2:]:
     _,a,z,feature,state=line.split('\t')
     if feature.startswith('size=') and float(state)>0:cores.append([int(a)+1,int(z)])
    nativecores=[[int(x.split('\t')[1]),int(x.split('\t')[2])] for x in baseline_trace.splitlines() if x.startswith('REGION') and x.split('\t')[5]=='1']
    assert cores==nativecores and len(cores)==2
    profiles.append({'case':name,'index':kind,'configuration':mode,'interval_mode':label,'intervals':intervals,'records':[{'site':list(k),'fields':v} for k,v in baseline.items()],'cores':cores,'all_target_fields_exact':True,'native_trace_exact':True,'indexed_records_audited':20,'unique_positions':len({k[1] for k in baseline})==len(baseline),'bam_sha256':hashlib.sha256((folder/'reads.bam').read_bytes()).hexdigest(),'index_sha256':hashlib.sha256(pathlib.Path(str(folder/'reads.bam')+'.'+kind).read_bytes()).hexdigest()})
   if name=='insertion' and kind=='bai':
    for label,ivs in [('evidence_span',['chr1:385-736']),('tight',['chr1:450-651']),('snp_only',['chr1:651-651']),('overlapping_partial',['chr1:385-600','chr1:550-736'])]:
     p,out,trace=call(folder,model,kind,ivs,'refuse-'+mode+'-'+label);assert p.returncode and 'partial caller intervals' in p.stderr
     original=folder/f'partial-{mode}-{label}.vcf';igv=folder/f'partial-{mode}-{label}.igv';extra=[]
     for iv in ivs:extra+=['-L',iv]
     run(gatk+['HaplotypeCaller','-R',folder/'ref.fa','-I',folder/'reads.bam','-O',original,'--assembly-region-out',igv]+args+extra)
     calls=decode(original);cores=[]
     for line in igv.read_text().splitlines()[2:]:
      _,a,z,feature,state=line.split('\t')
      if feature.startswith('size=') and float(state)>0:cores.append([int(a)+1,int(z)])
     partial.append({'case':label,'configuration':mode,'intervals':ivs,'original_records':[{'site':list(k),'fields':v} for k,v in calls.items()],'original_cores':cores,'fields_equal_to_whole':calls==baseline,'cores_equal_to_whole':cores==nativecores,'native_refused':True,'no_output_or_trace':True})
  print(name,kind,'complete',flush=True)
# Real stale index: append one sorted mapped record after index creation.
for kind in ['bai','csi']:
 source=W/'insertion'/kind
 for failure in ['missing','corrupt','stale_append','ambiguous','damaged_bam']:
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
  if failure=='stale_append':
   genome=''.join((folder/'ref.fa').read_text().splitlines()[1:]);data=(folder/'reads.bam').read_bytes();assert data[-28:]==bgzf(b'')
   extra=record(name='z_new',pos=405,seq=genome[405:716],cigar=((311,0),),qual=bytes([40]*311))
   (folder/'reads.bam').write_bytes(data[:-28]+bgzf(extra,31))
  if failure=='damaged_bam':(folder/'reads.bam').write_bytes((folder/'reads.bam').read_bytes()[:-35])
  for model in ['CONSERVATIVE','NONE']:
   p,out,trace=call(folder,model,kind,['chr1:1-650','chr1:500-1000'],'negative-'+model);assert p.returncode,(kind,failure)
   if failure=='stale_append':assert 'query disagrees with full scan' in p.stderr,p.stderr
   negative.append({'index':kind,'case':failure,'model':model,'exit':p.returncode,'reason':p.stderr.split('Err` value: ')[-1].split('\n')[0],'no_output_or_trace':True})
result={'stage':99,'scope':'whole-contig union only; mandatory scan audit, no speedup claim','profiles':profiles,'partial_interval_original_observations':partial,'negative_checks':negative,'all_gates_passed':True,'public_command_enabled':False}
(R/'docs/caller-index-results.json').write_text(json.dumps(result,indent=2)+'\n');print('passed',len(profiles),'original complete comparisons;',len(partial),'separate partial-interval original observations;',len(negative),'index refusals')
