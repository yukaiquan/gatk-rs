#!/usr/bin/env python3
"""Whole-interval producer witness before joint admission; no per-site output splicing."""
import pathlib,json,subprocess,random,argparse,hashlib
import pysam
from bam_fixtures import header,record,bgzf
from fasta_fixtures import write_reference
R=pathlib.Path(__file__).resolve().parents[1];p=argparse.ArgumentParser();p.add_argument('--out',type=pathlib.Path,required=True);a=p.parse_args();O=a.out.resolve();O.mkdir(parents=True,exist_ok=False)
J=R/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar';pin=json.loads((R/'docs/upstream-lock.json').read_text())['local_jar_sha256'];assert hashlib.sha256(J.read_bytes()).hexdigest()==pin
PROBE=R/'target/debug/examples/isolated_snp_annotations_probe';EX=R/'target/debug/examples/rust_joint_dev';IV='chr1:301-1250'
def run(args,rust=False):return subprocess.run(list(map(str,args)),capture_output=True,text=True,env={'PATH':''} if rust else None,timeout=180)
def rows(p):return [l for l in p.read_text().splitlines() if not l.startswith('#')]
reports=[]
for count,roles in [(3,[[0,1],[0],[]]),(4,[[0],[1],[0,1],[]]),(5,[[0],[1],[],[0],[1]])]:
 d=O/f'n{count}';d.mkdir();rng=random.Random(710701);genome=''.join(rng.choice('ACGT') for _ in range(1800));write_reference(d/'ref.fa',[('chr1',genome)]);ref=d/'ref.fa';t=ref.read_text();ref.write_text(t.replace(t.splitlines()[0],'>chr1',1));fi=(d/'ref.fa.fai').read_text().split('\t');fi[2]='6';(d/'ref.fa.fai').write_text('\t'.join(fi));samples=[]
 for i,sites in enumerate(roles):
  name=['Z','M','H','D','A'][i];reads=[]
  for site,position in enumerate([500,1000]):
   counts=[6+i%3,6] if site in sites else [6+i,0]
   for start,end in [(position-140,position+150),(position-120,position+130)]:
    for allele,n in enumerate(counts):
     for j in range(n):
      seq=list(genome[start:end])
      if allele:seq[position-1-start]='ACGT'[('ACGT'.index(seq[position-1-start])+1)%4]
      b=bytearray(record(name=f'r{len(reads):03}',pos=start,seq=''.join(seq),cigar=((end-start,0),),qual=bytes([40]*len(seq)),flag=16 if sites and j%3==0 else 0));b[13]=40 if i%2==0 else 60;reads.append(bytes(b))
  h=header(f'@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:1800\n@RG\tID:r\tSM:{name}\tPL:ILLUMINA\n',refs=(('chr1',1800),));bam=d/(name+'.bam');bam.write_bytes(bgzf(h+b''.join(reads),47));pysam.index(str(bam));original=d/(name+'.original.g.vcf');rust=d/(name+'.rust.g.vcf')
  r=run(['java','-XX:-UsePerfData','-Xmx512m','-jar',J,'HaplotypeCaller','-R',ref,'-I',bam,'-L',IV,'-ERC','GVCF','-O',original]);assert r.returncode==0,r.stderr
  if sites:
   q=run([PROBE,'separated',bam,ref,IV],True)
   if q.returncode==0:rust.write_text(q.stdout)
  else:q=run([EX,'reference',ref,bam,IV,rust],True)
  equal=q.returncode==0 and rows(rust)==rows(original)
  samples.append({'sample':name,'sites':sites,'bam_sha256':hashlib.sha256(bam.read_bytes()).hexdigest(),'original_rows':rows(original),'rust_rows':rows(rust) if rust.exists() else [],'returncode':q.returncode,'error':q.stderr,'exact':equal})
  print(count,name,'exact',equal,'error',q.stderr[:200],flush=True)
  if not equal:
   (O/'first-difference.json').write_text(json.dumps(samples[-1],indent=2)+'\n');raise SystemExit('first producer difference saved')
 reports.append({'count':count,'samples':samples})
(O/'results.json').write_text(json.dumps({'jar_sha256':pin,'families':reports,'interval':IV,'scope':'whole producer witness, not yet joint entry'},indent=2)+'\n');print('PASS',sum(len(x['samples']) for x in reports),'whole producers')
