#!/usr/bin/env python3
"""Generate independent native gVCFs contributing different real SNP alleles."""
import argparse,hashlib,json,pathlib,random,subprocess,sys
R=pathlib.Path(__file__).resolve().parents[1];sys.path.insert(0,str(R/'scripts'))
from bam_fixtures import bgzf,header,record
from fasta_fixtures import write_reference
p=argparse.ArgumentParser();p.add_argument('--out',required=True,type=pathlib.Path);a=p.parse_args()
O=a.out.resolve();J=R/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar';PY=R/'upstream/csi-oracle-venv/bin/python';EX=R/'target/debug/examples/native_combine_gvcfs_dev'
PIN='882e180707e0e6887885853fc486fa54098620fe9a80bdcdaaa655c7e3861365'
assert hashlib.sha256(J.read_bytes()).hexdigest()==PIN
cases=[('distinct_alt',3,10),('swapped_alt',3,10)]
def run(cmd,cwd,env=None):return subprocess.run(list(map(str,cmd)),cwd=cwd,env=env,capture_output=True,text=True,timeout=120)
def ok(cmd,d,label,env=None):
 r=run(cmd,d,env);(d/(label+'.stderr')).write_text(r.stderr);assert r.returncode==0,(label,r.stderr[-4000:]);return r.stdout

def java(tool,d,label,*args):return ok(['java','-XX:-UsePerfData','-Xmx512m','-jar',J,tool,'-R','ref.fa',*args],d,label)
def rows(path):return [l for l in path.read_text().splitlines() if not l.startswith('#')]
def parse(line):
 f=line.split('\t');info=dict(v.split('=',1) for v in f[7].split(';')) if f[7]!='.' else {}
 return dict(base=f[:7],info=info,format=f[8],samples=[dict(zip(f[8].split(':'),s.split(':'))) for s in f[9:]])
def snp(path):return next(parse(l) for l in rows(path) if l.split('\t')[4]!='<NON_REF>')
def hashes(d):return {n:hashlib.sha256((d/n).read_bytes()).hexdigest() for n in ['ref.fa','A.bam','B.bam','A.g.vcf','B.g.vcf','original.g.vcf','original.vcf']}
O.mkdir(parents=True,exist_ok=False);manifest={}
rng=random.Random(128019);genome=''.join(rng.choice('ACGT') for _ in range(900));pos=451;alt='ACGT'[('ACGT'.index(genome[pos-1])+1)%4]
for label,ref_reverse,alt_reverse in cases:
 if label in manifest:continue
 d=O/label;d.mkdir();write_reference(d/'ref.fa',[('chr1',genome)],width=60)
 (d/'ref.fa').write_bytes((d/'ref.fa').read_bytes().replace(b'>chr1 synthetic\n',b'>chr1\n',1));(d/'ref.fa.fai').write_text((d/'ref.fa.fai').read_text().replace('\t16\t','\t6\t',1))
 planned={}
 for sample,start in [('A',310),('B',360)]:
  h=header(f'@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:900\n@RG\tID:r\tSM:{sample}\tPL:ILLUMINA\n',refs=(('chr1',900),));records=[];counts=[0,0,0,0]
  for offset in range(12):
   for allele in range(2):
    i=start+offset;seq=list(genome[i:i+185]);is_alt=allele==1
    chosen='ACGT'[('ACGT'.index(genome[pos-1])+(1 if (sample=='A') != (label=='swapped_alt') else 2))%4]
    if is_alt:seq[pos-1-i]=chosen
    reverse=offset<(alt_reverse if allele else ref_reverse)
    if sample=='B':reverse=not reverse
    counts[(2 if is_alt else 0)+int(reverse)]+=1
    # SAM/BAM SEQ is stored in aligned orientation even when flag16 is set.
    records.append(record(name=f'r{len(records):03}',flag=16 if reverse else 0,pos=i,seq=''.join(seq),cigar=((len(seq),0),),qual=bytes([30 if sample=='B' and label=='swapped_alt' and allele else 40]*len(seq))))
  planned[sample]=counts;(d/(sample+'.bam')).write_bytes(bgzf(h+b''.join(records)))
  ok([PY,'-c','import pysam,sys;pysam.index(sys.argv[1])',sample+'.bam'],d,sample+'-index')
  java('HaplotypeCaller',d,sample,'-ERC','GVCF','-I',sample+'.bam','-L','chr1:300-560','-O',sample+'.g.vcf')
 java('CombineGVCFs',d,'original-combine','-V','A.g.vcf','-V','B.g.vcf','-O','original.g.vcf')
 java('GenotypeGVCFs',d,'original-genotype','-V','original.g.vcf','-O','original.vcf')
 observed=snp(d/'A.g.vcf')['samples'][0]['SB'];assert list(map(int,observed.split(',')))==planned['A'],(label,observed,planned)
 manifest[label]=dict(hashes=hashes(d),planned_bam_strands=planned,producer_sb=observed,original_final=snp(d/'original.vcf'))
(O/'prepared.json').write_text(json.dumps(manifest,indent=2)+'\n')

print(json.dumps({k:v['original_final'] for k,v in manifest.items()},indent=2))
