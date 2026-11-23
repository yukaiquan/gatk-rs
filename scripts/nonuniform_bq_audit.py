#!/usr/bin/env python3
"""Clean-build independent developer entry; synthetic fixtures and original oracle only."""
import pathlib,subprocess,tempfile,tarfile,io,os,json,random,hashlib,argparse
from bam_fixtures import header,record,bgzf
from fasta_fixtures import write_reference
R=pathlib.Path(__file__).resolve().parents[1];W=R/'tests/work';PY=R/'upstream/csi-oracle-venv/bin/python';J=R/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar'
assert hashlib.sha256(J.read_bytes()).hexdigest()==json.loads((R/'docs/upstream-lock.json').read_text())['local_jar_sha256']
def run(args,env=None):return subprocess.run(list(map(str,args)),cwd=R,capture_output=True,text=True,env=env,timeout=240)
def ok(args):
 p=run(args);assert p.returncode==0,p.stderr[-3000:];return p.stdout
def records(p):
 rows=[]
 for line in p.read_text().splitlines():
  if line.startswith('#'):continue
  f=line.split('\t');rows.append([f[0],f[1],f[3],f[4],{k:v for k,v in zip(f[8].split(':'),f[9].split(':')) if k in ['GT','PL','GQ','AD']}])
 return rows
checks=[]
with tempfile.TemporaryDirectory(prefix='quality-boundary-',dir=W) as tmp:
 root=pathlib.Path(tmp);build=root/'candidate';build.mkdir()
 with tarfile.open(fileobj=io.BytesIO(subprocess.check_output(['git','archive','HEAD'],cwd=R))) as tar:tar.extractall(build,filter='data')
 p=build/'src/bounded_caller/mod.rs';s=(R/'src/bounded_caller/mod.rs').read_text();p.write_text(s)
 ok([R/'scripts/cargo-local','build','--manifest-path',build/'Cargo.toml','--target-dir',build/'target','--release','--locked','--offline','--example','bounded_caller_dev'])
 exe=build/'target/release/examples/bounded_caller_dev';env={'PATH':''}
 for case,bq,mq in [(c,q,m) for c in ['snp','mixed','reference'] for q,m in [('ramp',40),('ramp',41),('ramp',60),('reverse',40),('reverse',60),(40,40),(40,60),(39,40),(41,40),(39,60),(41,60),(38,40),(42,40),(255,40),('ramp',39)]]:
  d=root/f'{case}-{bq}-{mq}';d.mkdir();rng=random.Random(710703 if case=='mixed' else 710701);genome=''.join(rng.choice('ACGT') for _ in range(1600));write_reference(d/'ref.fa',[('chr1',genome)])
  h=header('@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:1600\n@RG\tID:r\tSM:synthetic111\tPL:ILLUMINA\n',refs=(('chr1',1600),));rows=[]
  spans=[(300,750)] if case=='reference' else [(360,650),(380,630)]
  for a,z in spans:
   for allele in [0,1]:
    for j in range(6):
     seq=list(genome[a:z]);cigar=((z-a,0),)
     if allele and case!='reference':
      seq[499-a]='ACGT'[('ACGT'.index(seq[499-a])+1)%4]
      if case=='mixed':
       base=next(x for x in 'ACGT' if x not in genome[549:551]);seq[550-a:550-a]=[base];cigar=((550-a,0),(1,1),(z-550,0))
     rows.append(record(name=f'r{len(rows):03}',pos=a,seq=''.join(seq),cigar=cigar,qual=bytes([(41-(i+len(rows))%3 if bq=='reverse' else 39+(i+len(rows))%3) for i in range(len(seq))] if bq in ['ramp','reverse'] else [bq]*len(seq))))
  rows=[r[:13]+bytes([40+i%21 if mq==50 else mq])+r[14:] for i,r in enumerate(rows)]
  (d/'reads.bam').write_bytes(bgzf(h+b''.join(rows),47))
  ok([PY,'-c','import pysam,sys;pysam.index(sys.argv[1])',d/'reads.bam'])
  oracle=d/'original.vcf';op=run(['java','-XX:-UsePerfData','-Xmx512m','-jar',J,'HaplotypeCaller','-R',d/'ref.fa','-I',d/'reads.bam','-L','chr1:301-750','-O',oracle]);assert op.returncode==0,op.stderr[-1000:]
  accept=(bq in ['ramp','reverse'] or bq in [39,40,41]) and 40<=mq<=60
  for access in ['scan','indexed','csi']:
   if access=='csi':
    pathlib.Path(str(d/'reads.bam')+'.bai').unlink()
    ok([PY,'-c','import pysam,sys;pysam.index("-c",sys.argv[1])',d/'reads.bam'])
   out=d/(access+'.vcf');args=[exe,'--bam',d/'reads.bam','--reference',d/'ref.fa','--interval','chr1:301-750','--access','indexed' if access=='csi' else access,'--output',out]
   p=run(args,env)
   observed=records(out) if p.returncode==0 else None
   matched=(p.returncode==0 and observed==records(oracle)) if accept else (p.returncode!=0 and not out.exists())
   checks.append(dict(case=case,base_quality=bq,mapq=mq,access=access,expected_acceptance=accept,exit=p.returncode,original_records=records(oracle),rust_records=observed,matched=matched,reason=p.stderr.strip() if p.returncode else None))
  print(case,bq,mq,'observed',flush=True)
 harness_build=ok([R/'scripts/cargo-local','test','--manifest-path',build/'Cargo.toml','--target-dir',build/'target','--release','--locked','--offline','--test','bounded_caller_api','--no-run','--message-format=json'])
 harness=next(x['executable'] for x in map(json.loads,harness_build.splitlines()) if x.get('executable') and x['target']['name']=='bounded_caller_api')
 scope_guards=[];d=root/'snp-39-60'
 for profile,model in [(p,'CONSERVATIVE') for p in ['whole','padded','disconnected','shared_reference','shared_snp','shared_indel']]+[('quiet','NONE')]:
  out=d/'scope.vcf';trace=d/'scope.tsv';environment=dict(PATH='',GATK_RS_API_BAM=str(d/'reads.bam'),GATK_RS_API_FASTA=str(d/'ref.fa'),GATK_RS_API_PROFILE=profile,GATK_RS_API_MODEL=model,GATK_RS_API_ACCESS='scan',GATK_RS_API_INACTIVE='reject',GATK_RS_API_OUTPUT=str(out),GATK_RS_API_TRACE=str(trace))
  if profile!='whole':environment['GATK_RS_API_INTERVALS']='chr1:301-750'
  p=run([harness,'--ignored','--exact','explicit_config','--nocapture'],environment);assert p.returncode and not out.exists() and not trace.exists()
  assert 'unsupported primary evidence' in p.stderr,(profile,model,p.stderr)
  scope_guards.append(dict(profile=profile,model=model,refused=True,no_output=True))
 result=dict(stage=114,candidate_only=False,synthetic_only=True,original_version='4.7.0.0',checks=checks,original_commands=45,scope_guards=scope_guards)
(R/'docs/nonuniform-bq-results.json').write_text(json.dumps(result,indent=2)+'\n')
assert all(x['matched'] for x in checks),'candidate mismatch; see report'
