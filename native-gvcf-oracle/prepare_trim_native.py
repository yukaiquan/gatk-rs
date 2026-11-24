#!/usr/bin/env python3
"""Untouched HaplotypeCaller output from low-depth synthetic second ALT; no VCF editing."""
import pathlib,sys,subprocess,json,hashlib,argparse
R=pathlib.Path(__file__).resolve().parents[1];sys.path.insert(0,str(R/'scripts'))
from bam_fixtures import bgzf,header,record
p=argparse.ArgumentParser();p.add_argument('--out',required=True,type=pathlib.Path);a=p.parse_args();O=a.out.resolve();O.mkdir(parents=True,exist_ok=False)
base=R/'tests/work/distinct-alt/distinct_alt';J=R/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar';PY=R/'upstream/csi-oracle-venv/bin/python'
assert hashlib.sha256(J.read_bytes()).hexdigest()=='882e180707e0e6887885853fc486fa54098620fe9a80bdcdaaa655c7e3861365'
genome=''.join((base/'ref.fa').read_text().splitlines()[1:]);alt='ACGT'[('ACGT'.index(genome[450])+2)%4];manifest={}
def ok(cmd):
 r=subprocess.run(list(map(str,cmd)),capture_output=True,text=True,timeout=120);assert r.returncode==0,r.stderr[-3000:]
def rows(p):return [l for l in p.read_text().splitlines() if not l.startswith('#')]
for q in [20,21]:
 d=O/f'q{q}';d.mkdir()
 for name in ['ref.fa','ref.fa.fai','ref.dict','A.g.vcf']:(d/name).write_bytes((base/name).read_bytes())
 h=header('@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:900\n@RG\tID:r\tSM:B\tPL:ILLUMINA\n',refs=(('chr1',900),));rs=[]
 for offset in range(2):
  for allele in range(2):
   start=360+offset;seq=list(genome[start:start+185]);seq[450-start]=alt if allele else genome[450]
   rs.append(record(name=f'b{len(rs)}',flag=0 if allele else 16,pos=start,seq=''.join(seq),cigar=((185,0),),qual=bytes([q if allele else 40]*185)))
 (d/'B.bam').write_bytes(bgzf(h+b''.join(rs)));ok([PY,'-c','import pysam,sys;pysam.index(sys.argv[1])',d/'B.bam'])
 def java(t,*args):ok(['java','-XX:-UsePerfData','-Xmx512m','-jar',J,t,'-R',d/'ref.fa',*args])
 java('HaplotypeCaller','-ERC','GVCF','-I',d/'B.bam','-L','chr1:300-560','-O',d/'B.g.vcf')
 java('CombineGVCFs','-V',d/'A.g.vcf','-V',d/'B.g.vcf','-O',d/'original.g.vcf')
 java('GenotypeGVCFs','-V',d/'original.g.vcf','-O',d/'original.vcf')
 variants=[l for l in rows(d/'B.g.vcf') if l.split('\t')[4]!='<NON_REF>'];print(q,variants,rows(d/'original.vcf'),flush=True)
 manifest[f'q{q}']=dict(hashes={n:hashlib.sha256((d/n).read_bytes()).hexdigest() for n in ['ref.fa','A.g.vcf','B.bam','B.g.vcf','original.g.vcf','original.vcf']},source_B_variants=variants,final=rows(d/'original.vcf'))
(O/'prepared.json').write_text(json.dumps(manifest,indent=2)+'\n')
