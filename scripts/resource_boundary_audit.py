#!/usr/bin/env python3
"""Synthetic resource limits using two independent clean builds of the shared API harness."""
import pathlib,subprocess,json,os,tempfile,tarfile,io,random,hashlib,resource,time
from bam_fixtures import header,record,bgzf
from fasta_fixtures import write_reference
R=pathlib.Path(__file__).resolve().parents[1];W=R/'tests/work';W.mkdir(exist_ok=True)
TREE='8c39b582fdab7aeb6ae454854f8d56581fd8fadc';PY=R/'upstream/csi-oracle-venv/bin/python'
def run(cmd,**kw):return subprocess.run(list(map(str,cmd)),cwd=R,capture_output=True,text=True,timeout=240,**kw)
def ok(cmd):
 p=run(cmd);assert p.returncode==0,p.stderr[-4000:];return p.stdout
archive=subprocess.check_output(['git','archive',TREE],cwd=R)
def limits():
 resource.setrlimit(resource.RLIMIT_AS,(512*1024**2,512*1024**2));resource.setrlimit(resource.RLIMIT_CPU,(30,30))
checks=[];builds=[]
with tempfile.TemporaryDirectory(prefix='resource-boundary-',dir=W) as tmp:
 root=pathlib.Path(tmp);executables=[]
 for i in range(2):
  d=root/f'build{i}';d.mkdir()
  with tarfile.open(fileobj=io.BytesIO(archive)) as tar:tar.extractall(d,filter='data')
  assert not (d/'target').exists()
  text=ok([R/'scripts/cargo-local','test','--manifest-path',d/'Cargo.toml','--target-dir',d/'target','--release','--locked','--offline','--test','bounded_caller_api','--no-run','--message-format=json'])
  exe=next(x['executable'] for x in map(json.loads,text.splitlines()) if x.get('executable') and x['target']['name']=='bounded_caller_api');executables.append(exe)
  builds.append(dict(source_tree=TREE,clean_target=True,offline_locked=True,executable_sha256=hashlib.sha256(pathlib.Path(exe).read_bytes()).hexdigest()))
 cases=[('reference_2000',2000,500,4,0,'scan',True,None),('reference_2001',2001,500,4,0,'scan',False,'whole contig length'),('read_512',512,512,4,0,'scan',True,None),('read_513',513,513,4,0,'scan',False,'unsupported primary evidence'),('retained_256',400,200,128,0,'scan',True,None),('retained_257',400,200,128,0,'scan',False,'retained read budget'),('indexed_1024_bai',200,200,4,1020,'bai',True,None),('indexed_1025_bai',200,200,4,1021,'bai',False,'indexed caller record budget'),('indexed_1024_csi',200,200,4,1020,'csi',True,None),('indexed_1025_csi',200,200,4,1021,'csi',False,'indexed caller record budget'),('scan_100000',200,200,4,99996,'scan',True,None),('scan_100001',200,200,4,99997,'scan',False,'scan budget'),('bam_size_exact_invalid',200,200,4,0,'scan',False,None),('bam_size_over',200,200,4,0,'scan',False,'input must be a regular file <=64 MiB'),('fasta_size_over',200,200,4,0,'scan',False,'input must be a regular file <=64 MiB')]
 for name,length,span,depth,filtered,access,success,reason in cases:
  d=root/name;d.mkdir();rng=random.Random(470110);genome=''.join(rng.choice('ACGT') for _ in range(length));write_reference(d/'ref.fa',[('chr1',genome)])
  h=header(f'@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:{length}\n@RG\tID:r\tSM:synthetic110\tPL:ILLUMINA\n',refs=(('chr1',length),))
  # Filtered records are valid duplicate-flagged records: they count before filtering.
  filtered_record=record(name='filtered',flag=1024,pos=0,seq=genome[:min(span,length)],cigar=((min(span,length),0),),qual=bytes([40]*min(span,length)))
  data=bytearray(h);data.extend(filtered_record*filtered);retained=0
  for start in range(0,length,span):
   seq=genome[start:min(start+span,length)]
   for i in range(depth):
    data.extend(record(name=f'r{retained}',pos=start,seq=seq,cigar=((len(seq),0),),qual=bytes([40]*len(seq))));retained+=1
  if name=='retained_257':
   seq=genome[200:400];data.extend(record(name='extra',pos=200,seq=seq,cigar=((200,0),),qual=bytes([40]*200)));retained+=1
  (d/'reads.bam').write_bytes(bgzf(bytes(data)));del data
  if access!='scan':ok([PY,'-c','import pysam,sys;assert pysam.__version__=="0.23.3";pysam.index(*((["-c"] if sys.argv[2]=="csi" else [])+[sys.argv[1]]))',d/'reads.bam',access])
  if name.startswith('bam_size_'):
   with (d/'reads.bam').open('wb') as f:f.truncate(64*1024**2+(name=='bam_size_over'))
  if name=='fasta_size_over':
   with (d/'ref.fa').open('wb') as f:f.truncate(64*1024**2+1)
  initial={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in d.iterdir()};outputs=[];runs=[]
  for i,exe in enumerate(executables):
   out=d/f'build{i}.vcf';trace=d/f'build{i}.tsv';env={k:v for k,v in os.environ.items() if not k.startswith(('GATK_RS_API_','GATK_RS_OWNERSHIP_'))}
   env.update(PATH='',GATK_RS_OWNERSHIP_BAM='poisoned',GATK_RS_API_BAM=str(d/'reads.bam'),GATK_RS_API_FASTA=str(d/'ref.fa'),GATK_RS_API_MODEL='NONE',GATK_RS_API_PROFILE='whole',GATK_RS_API_ACCESS='scan' if access=='scan' else 'indexed',GATK_RS_API_INACTIVE='covered_reference',GATK_RS_API_OUTPUT=str(out),GATK_RS_API_TRACE=str(trace))
   started=time.monotonic();p=run([exe,'--ignored','--exact','explicit_config','--nocapture'],env=env,preexec_fn=limits);seconds=time.monotonic()-started
   assert p.returncode>=0,(name,'killed by external resource limit',p.returncode)
   assert (p.returncode==0)==success,(name,p.stderr[-4000:])
   message=p.stderr.split('Err` value: ')[-1].split('\n')[0] if p.returncode else None
   if success:
    assert all(v.startswith('#') for v in out.read_text().splitlines());outputs.append((out.read_bytes(),trace.read_bytes()))
    ok([PY,'-c','import pysam,sys;v=pysam.VariantFile(sys.argv[1]);assert list(v.header.samples)==["synthetic110"] and list(v)==[]',out])
   else:
    assert not out.exists() and not trace.exists()
    if reason:assert reason in message,(name,message)
    if name=='bam_size_exact_invalid':assert 'input must be a regular file' not in message
   runs.append(dict(build=i,exit=p.returncode,reason=message,seconds_observed=round(seconds,4),not_killed_by_limit=True))
  if success:assert outputs[0]==outputs[1]
  else:assert runs[0]['reason']==runs[1]['reason']
  for path,digest in initial.items():assert hashlib.sha256((d/path).read_bytes()).hexdigest()==digest
  assert not list(d.glob('.gatk-rust-output-*'))
  checks.append(dict(case=name,reference_length=length,retained_records=retained,filtered_records=filtered,access=access,expected_success=success,results=runs,reproducible_result=True,input_files_unchanged=True,no_output_on_failure=True,no_staging=True,input_sha256=initial))
  print(name,'passed',flush=True)
result=dict(stage=110,baseline='a1eee36dc6a8044a7dfa40de6deda47065464d67',builds=builds,checks=checks,synthetic_only=True,PATH_empty=True,child_limits={'address_space_bytes':512*1024**2,'CPU_seconds':30,'wall_timeout_seconds':240},temporary_directory_removed=not root.exists(),budgets_unchanged=True,CLI_enabled=False,scope='Clean test-harness builds of the same shared API, not acceptance of a public argv parser or a performance benchmark; exact-size invalid BAM is a guard-order probe only.')
(R/'docs/resource-boundary-results.json').write_text(json.dumps(result,indent=2)+'\n');print('Resource boundary audit passed',len(checks),'cases, two clean builds')
