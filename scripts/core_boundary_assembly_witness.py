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
with tempfile.TemporaryDirectory(prefix='q10-assembly-witness-',dir=W) as tmp:
 root=pathlib.Path(tmp)
 for snp_position in [500]:
  case,bq,mq='mixed','site10',60
  d=root/f'{case}-{snp_position}-{bq}-{mq}';d.mkdir();rng=random.Random(710703 if case=='mixed' else 710701);genome=''.join(rng.choice('ACGT') for _ in range(1600));write_reference(d/'ref.fa',[('chr1',genome)])
  h=header('@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:1600\n@RG\tID:r\tSM:synthetic111\tPL:ILLUMINA\n',refs=(('chr1',1600),));rows=[]
  spans=[(300,750)] if case=='reference' else [(360,650),(380,630)]
  for a,z in spans:
   for allele in [0,1]:
    for j in range(6):
     seq=list(genome[a:z]);cigar=((z-a,0),)
     if allele and case!='reference':
      seq[snp_position-1-a]='ACGT'[('ACGT'.index(seq[snp_position-1-a])+1)%4]
      if case=='mixed':
       base=next(x for x in 'ACGT' if x not in genome[549:551]);seq[550-a:550-a]=[base];cigar=((550-a,0),(1,1),(z-550,0))
     qualities=[40]*len(seq)
     if bq!='baseline':
      q=int(bq[-2:]);center=snp_position-1-a+(5 if bq.startswith('near') else 0)
      positions=range(0,5) if bq.startswith('left') else range(len(seq)-5,len(seq)) if bq.startswith('right') else range(center-2,center+3)
      for pos in positions:qualities[pos]=q
     rows.append(record(name=f'r{len(rows):03}',pos=a,seq=''.join(seq),cigar=cigar,qual=bytes(qualities)))

  rows=[r[:13]+bytes([40+i%21 if mq==50 else mq])+r[14:] for i,r in enumerate(rows)]
  (d/'reads.bam').write_bytes(bgzf(h+b''.join(rows),47))
  ok([PY,'-c','import pysam,sys;pysam.index(sys.argv[1])',d/'reads.bam'])
  oracle=d/'original.vcf';op=run(['java','-XX:-UsePerfData','-Xmx512m','-jar',J,'HaplotypeCaller','-R',d/'ref.fa','-I',d/'reads.bam','-L','chr1:301-750','-O',oracle,'--debug-assembly-variants-out',d/'assembly.vcf','--assembly-region-out',d/'regions.igv']);assert op.returncode==0,op.stderr[-1000:]
  candidates=[]
  for line in (d/'assembly.vcf').read_text().splitlines():
   if line.startswith('#'):continue
   f=line.split('\t');candidates.append(dict(contig=f[0],position=int(f[1]),reference=f[3],alternate=f[4],info=f[7]))
  result=dict(stage='117-supplement',original_version='4.7.0.0',original_commands=1,assembly_candidates=candidates,final_records=records(oracle),original_regions=(d/'regions.igv').read_text(),fixture_sha256={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in [d/'reads.bam',d/'ref.fa']})
  assert any(x['position']==500 for x in candidates),candidates
  assert [x[1] for x in result['final_records']]==['550']
(R/'docs/core-boundary-assembly-witness.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps(result,indent=2))
