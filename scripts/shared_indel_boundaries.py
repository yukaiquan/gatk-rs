#!/usr/bin/env python3
"""Compare one shared SNP using independent calling and original intermediate evidence."""
import pathlib,json,subprocess,os,hashlib,random,collections
from bam_fixtures import header,record,bgzf
from fasta_fixtures import write_reference
R=pathlib.Path(__file__).resolve().parents[1];W=R/'tests/work/shared-indel';W.mkdir(parents=True,exist_ok=True)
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
 env=dict(os.environ,PATH='',GATK_RS_OWNERSHIP_QUIET_INTERVAL='1',GATK_RS_OWNERSHIP_PADDED_READS='1',GATK_RS_OWNERSHIP_DISCONNECTED='1',GATK_RS_OWNERSHIP_SHARED_DOMAINS='1',GATK_RS_OWNERSHIP_SHARED_INDEL='1',GATK_RS_OWNERSHIP_DISJOINT_CLIP='1',GATK_RS_OWNERSHIP_BAM=str(folder/'reads.bam'),GATK_RS_OWNERSHIP_FASTA=str(folder/'ref.fa'),GATK_RS_OWNERSHIP_MODEL=model,GATK_RS_OWNERSHIP_OUTPUT=str(out),GATK_RS_OWNERSHIP_TRACE=str(trace))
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
 env=dict(os.environ,PATH='',GATK_RS_OWNERSHIP_QUIET_INTERVAL='1',GATK_RS_OWNERSHIP_PADDED_READS='1',GATK_RS_OWNERSHIP_DISCONNECTED='1',GATK_RS_OWNERSHIP_SHARED_DOMAINS='1',GATK_RS_OWNERSHIP_SHARED_INDEL='1',GATK_RS_OWNERSHIP_DISJOINT_CLIP='1',GATK_RS_OWNERSHIP_BAM=str(folder/'reads.bam'),GATK_RS_OWNERSHIP_FASTA=str(folder/'ref.fa'),GATK_RS_OWNERSHIP_MODEL=model,GATK_RS_OWNERSHIP_OUTPUT=str(out),GATK_RS_OWNERSHIP_TRACE=str(trace))
 for k in ['GATK_RS_OWNERSHIP_INDEXED','GATK_RS_OWNERSHIP_INTERVALS']:env.pop(k,None)
 if kind!='scan':env['GATK_RS_OWNERSHIP_INDEXED']='1'
 if intervals:env['GATK_RS_OWNERSHIP_INTERVALS']=';'.join(intervals)
 p=proc([binary,'--ignored','--exact','audit','--nocapture'],env)
 if p.returncode:assert not out.exists() and not trace.exists()
 return p,out,trace



run(['java','-XX:-UsePerfData','-m','jdk.compiler/com.sun.tools.javac.Main','-proc:none','-cp',J,'-d',W,R/'tests/oracles/ActivityAttachmentProbe.java'])
def compare(folder,name,kind,mode,args,model,ivs,label):
 traces=[]
 for access in ['scan',kind]:
  p,out,tr=call(folder,model,access,ivs,f'native-{mode}-{label}-{access}');assert not p.returncode,(name,access,p.stderr)
  traces.append('\n'.join(x for x in tr.read_text().splitlines() if not x.startswith('INDEX_AUDIT')))
 assert traces[0]==traces[1]
 rows=[x.split('\t') for x in tr.read_text().splitlines()];regions=[x for x in rows if x[0]=='REGION'];windows=[x for x in rows if x[0]=='WINDOW']
 original=folder/f'original-{mode}-{label}.vcf';igv=original.with_suffix('.igv');pairs=original.with_suffix('.pairs');assembly_state=original.with_suffix('.assembly')
 run(gatk+['HaplotypeCaller','-R',folder/'ref.fa','-I',folder/'reads.bam','-O',original,*sum((['-L',v] for v in ivs or []),[]),'--assembly-region-out',igv,'--pair-hmm-results-file',pairs,'--debug-assembly-region-state',assembly_state]+args)
 assert decode(out)==decode(original),(name,kind,mode,decode(out),decode(original))
 cores=[]
 for line in igv.read_text().splitlines()[2:]:
  _,a,z,feature,state=line.split('\t')
  if feature.startswith('size=') and float(state)>0:cores.append([int(a)+1,int(z)])
 assert cores==[[int(x[1]),int(x[2])] for x in regions if x[5]=='1']
 import re
 original_attachments={}
 state=assembly_state.read_text().splitlines()
 for i,line in enumerate(state):
  m=re.fullmatch(r'chr1:(\d+)-(\d+)',line)
  if m and i+1<len(state) and state[i+1].startswith('Number of reads in region: '):
   n=int(state[i+1].split(': ')[1].split()[0]);original_attachments[tuple(map(int,m.groups()))]=[v.split()[0] for v in state[i+2:i+2+n]]
 dump=[x.split() for x in pairs.read_text().splitlines() if x and not x.startswith('#')]
 refs=list(dict.fromkeys(x[0] for x in dump if x[0] in genome));buckets={r:[] for r in refs}
 for d in dump:
  matches=[r for r in refs if d[0][:15]==r[:15] and d[0][-15:]==r[-15:]];assert len(matches)==1
  buckets[matches[0]].append(d)
 details=[]
 for w in windows:
  rid=w[1];a,z=map(int,w[2:4]);region=regions[int(rid)]
  ref=next(r for r in refs if genome.index(r)+1==a);assert genome.index(ref)+len(ref)==z
  block=buckets[ref];haps=list(dict.fromkeys(d[0] for d in block));assert set(haps)=={x[2] for x in rows if x[0]=='HAP' and x[1]==rid}
  oreads=[]
  for i in range(0,len(block),len(haps)):
   group=block[i:i+len(haps)];assert [x[0] for x in group]==haps
   d=group[0];oreads.append('\t'.join([d[1]]+[','.join(str(ord(c)-33) for c in q) for q in d[2:6]]))
  nreads=['\t'.join(x[5:]) for x in rows if x[0]=='READ' and x[1]==rid];assert collections.Counter(oreads)==collections.Counter(nreads),(name,mode,'prepared')
  expected=run(['java','-XX:-UsePerfData','-Xmx512m','-cp',f'{W}:{J}','ActivityAttachmentProbe',folder/'reads.bam',region[3],region[4],a,z]).splitlines()
  attachments=['\t'.join(['ATTACH']+x[2:]) for x in rows if x[0]=='ATTACH' and x[1]==rid]
  trims=['\t'.join(['TRIM']+x[2:6]) for x in rows if x[0]=='READ' and x[1]==rid]
  assert collections.Counter(attachments)==collections.Counter(x for x in expected if x.startswith('ATTACH\t'))
  attached_names=[x[2] for x in rows if x[0]=='ATTACH' and x[1]==rid]
  assert collections.Counter(attached_names)==collections.Counter(original_attachments[tuple(map(int,region[1:3]))]),(name,mode,'actual original attachments')

  assert trims==[x for x in expected if x.startswith('TRIM\t')]
  details.append(dict(core=region[1:3],padded=region[3:5],window=[a,z],attached_names=[x[2] for x in rows if x[0]=='ATTACH' and x[1]==rid],candidates_exact=True,prepared_reads_exact=True,component_attachment_exact=True,original_attached_names_exact=True))
 selection=[x for x in rows if x[0] in ['SELECT','EXCLUDE','OUTSIDE']]
 return dict(interval_mode=label,intervals=ivs,case=name,index=kind,configuration=mode,cores=cores,details=details,selection=selection,target_fields_exact=True,scan_index_trace_exact=True,records=[dict(site=list(k),fields=v) for k,v in decode(out).items()])





from shared_domains_index import omit
requests=['chr1:350-505','chr1:600-751'];negative=[];observations=[]
def mutation(case):
 def change(rows):
  start=365 if case=='repeat_shift' else 400
  cut=449 if case=='repeat_shift' else 506 if case=='outside_boundary' else 450
  size=2 if case=='longer_gap' else 1
  for i in range(2):
   seq=genome[start:700];cigar=((700-start,0),)
   if i or case=='two_shared_loci':
    if case=='two_shared_loci':cut=450 if i==0 else 651
    offset=cut-start;ins=('A' if case=='repeat_shift' else next(b for b in 'ACGT' if b not in genome[cut-1:cut+1]))*size
    if case=='two_domain_events':
     seq=list(seq);at=651-start-1;seq[at]='ACGT'[('ACGT'.index(seq[at])+1)%4];seq=''.join(seq)
    seq=seq[:offset]+ins+seq[offset:];cigar=((offset,0),(size,1),(700-cut,0))
   rows.append(dict(name='shared0' if case=='duplicate_name' else f'shared{i}',pos=start,seq=seq,cigar=cigar,qual=bytes([40]*len(seq))))
  if case=='late_partial':rows.append(dict(name='partial',pos=605,seq=genome[605:640],cigar=((35,0),),qual=bytes([40]*35)))
  rows.sort(key=lambda r:(r['pos'],r['name']))
 return change
for name,expected in [('two_shared_loci','one shared event locus'),('two_domain_events','exactly one one-base internal indel'),('outside_boundary','shared indel intersects foreign active padding'),('repeat_shift','shared indel normalization changes event coordinates'),('longer_gap','exactly one one-base internal indel'),('duplicate_name','duplicate read name'),('late_partial','short or partial-site evidence')]:
 folder=fixture(name,[] if name=='two_shared_loci' else [651],[(365,490),(375,480),(610,726),(620,716)] if name=='repeat_shift' else [(375,490),(385,480),(610,726),(620,716)],gap=('I',449 if name=='repeat_shift' else 450,1),change=mutation(name))
 for access in ['scan','bai','csi']:
  if access!='scan':index(folder,access)
  for mode,args,model in [('default',[],'CONSERVATIVE'),('controlled',controlled,'NONE')]:
   p,out,tr=call(folder,model,access,requests,f'negative-{access}-{model}');reason=p.stderr.split('Err` value: ')[-1].split('\n')[0]
   assert p.returncode and expected in reason,(name,access,reason)
   negative.append(dict(case=name,index=access,model=model,reason=reason,no_output_or_trace=True))
   if access=='bai' and name in ['two_shared_loci','two_domain_events','outside_boundary','repeat_shift']:
    original=folder/f'original-{mode}-observation.vcf';igv=original.with_suffix('.igv')
    run(gatk+['HaplotypeCaller','-R',folder/'ref.fa','-I',folder/'reads.bam','-O',original,'--assembly-region-out',igv]+sum((['-L',v] for v in requests),[])+args)
    observations.append(dict(case=name,configuration=mode,index=access,original_records=[dict(site=list(k),fields=v) for k,v in decode(original).items()],native_refused=True,reason=reason,no_output_or_trace=True))
for kind in ['bai','csi']:
 source=W/'left_insert'/kind
 for failure in ['missing','corrupt','omit_shared','ambiguous','damaged_bam']:
  folder=W/(kind+'-'+failure);folder.mkdir(exist_ok=True)
  for f in source.iterdir():
   if f.name in ['reads.bam','ref.fa','ref.fa.fai','ref.dict','reads.bam.'+kind]:shutil.copyfile(f,folder/f.name)
  side=pathlib.Path(str(folder/'reads.bam')+'.'+kind)
  for suffix in ['bai','csi']:
   p=pathlib.Path(str(folder/'reads.bam')+'.'+suffix)
   if p!=side:p.unlink(missing_ok=True)
  skipped=None
  if failure=='missing':side.unlink()
  if failure=='corrupt':side.write_bytes(b'broken')
  if failure=='ambiguous':pathlib.Path(str(folder/'reads.bam')+('.csi' if kind=='bai' else '.bai')).write_bytes(side.read_bytes())
  if failure=='omit_shared':
   skipped=json.loads(run([py,'-c',"""import pysam,sys,json
f=pysam.AlignmentFile(sys.argv[1],'rb')
while True:
 a=f.tell()
 try:r=next(f)
 except StopIteration:raise AssertionError('missing shared record')
 if r.query_name=='shared1':print(json.dumps([a,f.tell()]));break
""",folder/'reads.bam']))
   omit(side,*skipped)
   assert (folder/'reads.bam').read_bytes()==(source/'reads.bam').read_bytes()
  if failure=='damaged_bam':(folder/'reads.bam').write_bytes((folder/'reads.bam').read_bytes()[:-35])
  for mode,args,model in [('default',[],'CONSERVATIVE'),('controlled',controlled,'NONE')]:
   p,out,tr=call(folder,model,kind,requests,'negative-'+model);reason=p.stderr.split('Err` value: ')[-1].split('\n')[0];assert p.returncode
   if failure=='omit_shared':assert 'query disagrees with full scan' in reason,reason
   negative.append(dict(case=failure,index=kind,model=model,reason=reason,omitted_record_offsets=skipped,no_output_or_trace=True))
   if failure=='omit_shared':
    original=folder/f'original-{mode}-observation.vcf'
    run(gatk+['HaplotypeCaller','-R',folder/'ref.fa','-I',folder/'reads.bam','-O',original]+sum((['-L',v] for v in requests),[])+args)
    calls=decode(original);assert len(calls)==2 and all(v['AD']=='11,10' for v in calls.values()),calls
    observations.append(dict(case=failure,index=kind,configuration=mode,original_records=[dict(site=list(k),fields=v) for k,v in calls.items()],native_refused=True,no_output_or_trace=True,interpretation='index omits the shared alternate record; original AD becomes 11,10 at both loci, native integrity audit rejects'))
(R/'docs/shared-indel-boundaries.json').write_text(json.dumps(dict(stage=105,negative_checks=negative,original_observations=observations),indent=2)+'\n')
print('passed',len(negative),'refusals and',len(observations),'separate original observations')
