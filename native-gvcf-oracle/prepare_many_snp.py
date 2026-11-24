#!/usr/bin/env python3
"""Unedited native gVCFs from synthetic high-quality reads at five separated SNPs with mixed contributors."""
import argparse,hashlib,json,pathlib,random,subprocess,sys
R=pathlib.Path(__file__).resolve().parents[1];sys.path.insert(0,str(R/'scripts'))
from bam_fixtures import bgzf,header,record
from fasta_fixtures import write_reference
p=argparse.ArgumentParser();p.add_argument('--out',required=True,type=pathlib.Path);p.add_argument('--high-shapes',action='store_true');p.add_argument('--trim-high',action='store_true');a=p.parse_args()
O=a.out.resolve();J=R/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar';PY=R/'upstream/csi-oracle-venv/bin/python';EX=R/'target/debug/examples/native_combine_gvcfs_dev'
PIN='882e180707e0e6887885853fc486fa54098620fe9a80bdcdaaa655c7e3861365'
assert hashlib.sha256(J.read_bytes()).hexdigest()==PIN
cases=[('mixed_five',['high','single','distinct','high','high']),('reordered_five',['distinct','high','single','high','high']),('mixed_three',['single','distinct','high']),('mixed_four',['high','distinct','single','high']),('high_five',['high']*5)]
if a.high_shapes:
 cases=[('new_shapes',['high-single','single','high-distinct','low-distinct','high']),('new_reordered',['high','low-distinct','high-distinct','single','high-single'])]
if a.trim_high:
 cases=[('trim_strong_A',['high','trim-high','single','low-distinct','high-distinct']),('trim_strong_B',['high','trim-high','single','low-distinct','high-distinct'])]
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
rng=random.Random(128019);genome=''.join(rng.choice('ACGT') for _ in range(2000));pos=451;alt='ACGT'[('ACGT'.index(genome[pos-1])+1)%4]
for label,profiles in cases:
 if label in manifest:continue
 d=O/label;d.mkdir();write_reference(d/'ref.fa',[('chr1',genome)],width=60)
 (d/'ref.fa').write_bytes((d/'ref.fa').read_bytes().replace(b'>chr1 synthetic\n',b'>chr1\n',1));(d/'ref.fa.fai').write_text((d/'ref.fa.fai').read_text().replace('\t16\t','\t6\t',1))
 for sample,start in [('A',310),('B',360)]:
  h=header(f'@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:2000\n@RG\tID:r\tSM:{sample}\tPL:ILLUMINA\n',refs=(('chr1',2000),));records=[]
  for site in range(len(profiles)):
   locus=451+250*site;alternative='ACGT'[('ACGT'.index(genome[locus-1])+1)%4]
   weak=profiles[site]=='trim-high' and sample!=label[-1]
   for offset in range(2 if weak or profiles[site]=='low-distinct' else 12):
    for allele in range(2):
     i=start+250*site+offset;seq=list(genome[i:i+185]);kind=profiles[site];contributes=not kind.endswith('single') or sample=='A'
     if (kind.endswith('distinct') or kind=='trim-high') and sample=='B': alternative='ACGT'[('ACGT'.index(genome[locus-1])+2)%4]
     is_alt=contributes and (offset>0 if kind.startswith('high') or (kind=='trim-high' and not weak) else allele==1)
     if is_alt:seq[locus-1-i]=alternative
     reverse=(offset<(10 if allele else 3)) if site%2 else False
     if kind=='trim-high':reverse=(not is_alt) if weak else False
     quality=80 if kind.startswith('high') or (kind=='trim-high' and not weak) else 20 if (weak or kind=='low-distinct') and is_alt else 40
     encoded=bytearray(record(name=f'r{len(records):03}',flag=16 if reverse else 0,pos=i,seq=''.join(seq),cigar=((len(seq),0),),qual=bytes([quality]*len(seq))))
     encoded[13]=60 if weak or kind=='low-distinct' else quality # BAM core MAPQ byte, after block size/refID/pos and read-name length
     records.append((i,bytes(encoded)))
  for i in [480+250*k+j for k in range(len(profiles)-1) for j in range(12)]:
   seq=genome[i:i+185];records.append((i,record(name=f'bridge{i}',pos=i,seq=seq,cigar=((185,0),),qual=bytes([40]*185))))
  records=[r for _,r in sorted(records,key=lambda x:x[0])]
  (d/(sample+'.bam')).write_bytes(bgzf(h+b''.join(records)))
  ok([PY,'-c','import pysam,sys;pysam.index(sys.argv[1])',sample+'.bam'],d,sample+'-index')
  java('HaplotypeCaller',d,sample,'-ERC','GVCF','-I',sample+'.bam','-L',f'chr1:300-{610+250*(len(profiles)-1)}','-O',sample+'.g.vcf')
 java('CombineGVCFs',d,'original-combine','-V','A.g.vcf','-V','B.g.vcf','-O','original.g.vcf')
 java('GenotypeGVCFs',d,'original-genotype','-V','original.g.vcf','-O','original.vcf')
 manifest[label]=dict(profiles=profiles,hashes=hashes(d),original_final=[parse(l) for l in rows(d/'original.vcf')])
(O/'prepared.json').write_text(json.dumps(manifest,indent=2)+'\n')

print(json.dumps({k:v['original_final'] for k,v in manifest.items()},indent=2))
