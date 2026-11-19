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

def gap_variant(rows):
 for allele in range(2):
  for j in range(10):
   seq=list(genome[475:525])
   if allele:seq[24]='ACGT'[('ACGT'.index(seq[24])+1)%4]
   rows.append(dict(name=f'gap_{allele}_{j}',pos=475,seq=''.join(seq),cigar=((50,0),),qual=bytes([40]*50)))
 rows.sort(key=lambda r:(r['pos'],r['name']))
profiles=[];relationships=[];observations=[]
for name,op,change in [('insertion','I',None),('deletion','D',None),('unrequested_snp','I',gap_variant)]:
 root=fixture(name,[251],[(150,350),(170,330),(650,850),(670,830)],gap=(op,750,1),change=change)
 for kind in ['bai','csi']:
  folder=root/kind;folder.mkdir(exist_ok=True)
  for f in root.iterdir():
   if f.name in ['reads.bam','ref.fa','ref.fa.fai','ref.dict']:shutil.copyfile(f,folder/f.name)
  index(folder,kind)
  for mode,args,model in [('default',[],'CONSERVATIVE'),('controlled',controlled,'NONE')]:
   modes=[('joint',['chr1:101-350','chr1:651-900']),('reverse_duplicate',['chr1:651-900','chr1:101-350','chr1:651-900']),('left',['chr1:101-350']),('right',['chr1:651-900'])]
   if name!='unrequested_snp':modes.append(('whole',None))
   by_mode={}
   for label,ivs in modes:
    result=compare(folder,name,kind,mode,args,model,ivs,label);profiles.append(result);by_mode[label]={tuple(v['site']):v['fields'] for v in result['records']}
   assert not by_mode['left'].keys()&by_mode['right'].keys()
   assert by_mode['joint']==by_mode['reverse_duplicate']=={**by_mode['left'],**by_mode['right']}
   if name!='unrequested_snp':assert by_mode['joint']==by_mode['whole']
   relationships.append(dict(case=name,index=kind,configuration=mode,joint_equals_separate_union=True,reverse_duplicate_exact=True,whole_equivalent=name!='unrequested_snp'))
   if name=='unrequested_snp':
    original=folder/f'original-{mode}-whole-observation.vcf'
    run(gatk+['HaplotypeCaller','-R',folder/'ref.fa','-I',folder/'reads.bam','-O',original]+args)
    calls=decode(original);assert len(calls)==3 and any(k[1]=='500' for k in calls)
    assert {k:v for k,v in calls.items() if k[1]!='500'}==by_mode['joint']
    p,out,tr=call(folder,model,kind,None,'refused-whole-'+mode);assert p.returncode and 'require one or two active regions' in p.stderr
    observations.append(dict(case=name,index=kind,configuration=mode,original_whole_records=[dict(site=list(k),fields=v) for k,v in calls.items()],additional_unrequested_position=500,native_whole_refused=True,no_output_or_trace=True,interpretation='original whole includes an unrequested gap variant; not equivalent to interval union'))
  print(name,kind,'passed',flush=True)
 (W/'checkpoint.json').write_text(json.dumps(dict(profiles=profiles,relationships=relationships,observations=observations),indent=2)+'\n')
(R/'docs/disconnected-results.json').write_text(json.dumps(dict(stage=102,profiles=profiles,relationships=relationships,original_whole_observations=observations,public_command_enabled=False),indent=2)+'\n')
print('passed',len(profiles),'complete comparisons and',len(observations),'non-equivalent original whole observations')
