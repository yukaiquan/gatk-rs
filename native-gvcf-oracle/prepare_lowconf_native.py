#!/usr/bin/env python3
"""Untouched default HaplotypeCaller gVCFs spanning joint no-call/one/two ALT output."""
import pathlib,sys,subprocess,json,hashlib,argparse
R=pathlib.Path(__file__).resolve().parents[1];sys.path.insert(0,str(R/'scripts'))
from bam_fixtures import bgzf,header,record
p=argparse.ArgumentParser();p.add_argument('--out',required=True,type=pathlib.Path);a=p.parse_args();O=a.out.resolve();O.mkdir(parents=True,exist_ok=False)
base=R/'tests/work/distinct-alt/distinct_alt';J=R/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar';PY=R/'upstream/csi-oracle-venv/bin/python';PIN='882e180707e0e6887885853fc486fa54098620fe9a80bdcdaaa655c7e3861365';assert hashlib.sha256(J.read_bytes()).hexdigest()==PIN
genome=''.join((base/'ref.fa').read_text().splitlines()[1:]);manifest={}
def ok(cmd):
 r=subprocess.run(list(map(str,cmd)),capture_output=True,text=True,timeout=120);assert r.returncode==0,r.stderr[-3000:]
def rows(p):return [l for l in p.read_text().splitlines() if not l.startswith('#')]
for qa,qb in [(20,20),(20,21),(21,21)]:
 name=f'q{qa}-{qb}';d=O/name;d.mkdir()
 for n in ['ref.fa','ref.fa.fai','ref.dict']:(d/n).write_bytes((base/n).read_bytes())
 def java(t,*args):ok(['java','-XX:-UsePerfData','-Xmx512m','-jar',J,t,'-R',d/'ref.fa',*args])
 source={}
 for sample,start,q,k in [('A',310,qa,1),('B',360,qb,2)]:
  alt='ACGT'[('ACGT'.index(genome[450])+k)%4];h=header(f'@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:900\n@RG\tID:r\tSM:{sample}\tPL:ILLUMINA\n',refs=(('chr1',900),));rs=[]
  for offset in range(2):
   for allele in range(2):
    pos=start+offset;seq=list(genome[pos:pos+185]);seq[450-pos]=alt if allele else genome[450]
    rs.append(record(name=f'{sample}{len(rs)}',flag=0 if allele or sample=='A' else 16,pos=pos,seq=''.join(seq),cigar=((185,0),),qual=bytes([q if allele else 40]*185)))
  bam=d/(sample+'.bam');bam.write_bytes(bgzf(h+b''.join(rs)));ok([PY,'-c','import pysam,sys;pysam.index(sys.argv[1])',bam]);java('HaplotypeCaller','-ERC','GVCF','-I',bam,'-L','chr1:300-560','-O',d/(sample+'.g.vcf'))
  source[sample]=[l for l in rows(d/(sample+'.g.vcf')) if l.split('\t')[4]!='<NON_REF>']
 java('CombineGVCFs','-V',d/'A.g.vcf','-V',d/'B.g.vcf','-O',d/'original.g.vcf');java('GenotypeGVCFs','-V',d/'original.g.vcf','-O',d/'original.vcf')
 manifest[name]=dict(hashes={n:hashlib.sha256((d/n).read_bytes()).hexdigest() for n in ['ref.fa','A.bam','B.bam','A.g.vcf','B.g.vcf','original.g.vcf','original.vcf']},source=source,final=rows(d/'original.vcf'));print(name,source,manifest[name]['final'],flush=True)
(O/'prepared.json').write_text(json.dumps(manifest,indent=2)+'\n')
