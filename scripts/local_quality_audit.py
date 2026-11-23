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
 for case,bq,mq in [(c,q,40) for c in ['snp','mixed','reference'] for q in ['site30','near35','site38','left30','right30','patchmix','baseline','site29','left10','site10','long30','split30']]+[('lowcoverage','site30',40),('uncovered','site30',40)]:
  d=root/f'{case}-{bq}-{mq}';d.mkdir();rng=random.Random(710703 if case=='mixed' else 710701);genome=''.join(rng.choice('ACGT') for _ in range(1600));write_reference(d/'ref.fa',[('chr1',genome)])
  h=header('@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:1600\n@RG\tID:r\tSM:synthetic111\tPL:ILLUMINA\n',refs=(('chr1',1600),));rows=[]
  spans=[(300,750)] if case in ['reference','lowcoverage'] else [(360,650),(380,630)]
  for a,z in spans:
   for allele in [0,1]:
    for j in range(1 if case=='lowcoverage' else 6):
     seq=list(genome[a:z]);cigar=((z-a,0),)
     if allele and case not in ['reference','lowcoverage','uncovered']:
      seq[499-a]='ACGT'[('ACGT'.index(seq[499-a])+1)%4]
      if case=='mixed':
       base=next(x for x in 'ACGT' if x not in genome[549:551]);seq[550-a:550-a]=[base];cigar=((550-a,0),(1,1),(z-550,0))
     qualities=[40]*len(seq)
     if bq!='baseline':
      q=30 if bq=='patchmix' else int(bq[-2:]);center=499-a+(5 if bq.startswith('near') else 0)
      positions=range(0,5) if bq.startswith('left') else range(len(seq)-5,len(seq)) if bq.startswith('right') else range(center-2,center+3)
      if bq=='long30':positions=range(center-2,center+4)
      if bq=='split30':positions=[center-2,center+2]
      for i,pos in enumerate(positions):qualities[pos]=(30+i*2 if bq=='patchmix' else q)
     rows.append(record(name=f'r{len(rows):03}',pos=a,seq=''.join(seq),cigar=cigar,qual=bytes(qualities)))

  rows=[r[:13]+bytes([40+i%21 if mq==50 else mq])+r[14:] for i,r in enumerate(rows)]
  (d/'reads.bam').write_bytes(bgzf(h+b''.join(rows),47))
  ok([PY,'-c','import pysam,sys;pysam.index(sys.argv[1])',d/'reads.bam'])
  oracle=d/'original.vcf';op=run(['java','-XX:-UsePerfData','-Xmx512m','-jar',J,'HaplotypeCaller','-R',d/'ref.fa','-I',d/'reads.bam','-L','chr1:301-750','-O',oracle]);assert op.returncode==0,op.stderr[-1000:]
  accept=bq in ['site30','near35','site38','left30','right30','patchmix','baseline'] and case not in ['lowcoverage','uncovered']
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
 result=dict(stage=115,candidate_only=False,synthetic_only=True,original_version='4.7.0.0',checks=checks,original_commands=38)
(R/'docs/local-quality-results.json').write_text(json.dumps(result,indent=2)+'\n')
assert all(x['matched'] for x in checks),'local quality mismatch; see report'
