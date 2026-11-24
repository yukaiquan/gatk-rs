#!/usr/bin/env python3
"""Untouched original gVCFs with three/four/five samples with one to five SNPs and explicit zero/six-site rejection witnesses."""
import argparse,hashlib,json,pathlib,random,subprocess,sys
R=pathlib.Path(__file__).resolve().parents[1];sys.path.insert(0,str(R/'scripts'))
from bam_fixtures import bgzf,header,record
from fasta_fixtures import write_reference
p=argparse.ArgumentParser();p.add_argument('--out',required=True,type=pathlib.Path);a=p.parse_args()
O=a.out.resolve();J=R/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar';PY=R/'upstream/csi-oracle-venv/bin/python'
PIN='882e180707e0e6887885853fc486fa54098620fe9a80bdcdaaa655c7e3861365'
assert hashlib.sha256(J.read_bytes()).hexdigest()==PIN
cases=[]
patterns={
 'three':{1:['single'],2:['full','full'],4:['single','full','trim','full'],5:['trim','single','full','trim','single']},
 'four':{1:['full'],2:['trim','trim'],4:['trim','single','full','trim'],5:['full','trim','single','full','trim']},
 'five':{1:['trim'],2:['single','single'],4:['full','full','single','trim'],5:['single','full','trim','full','single']}}
for prefix,matrix in patterns.items():
 names=list('ABC' if prefix=='three' else 'ABCD' if prefix=='four' else 'ABCDE')
 for n,profiles in matrix.items():
  donors=[]
  for site,profile in enumerate(profiles):
   # Rotate both roles, including source columns at the ends of the cohort.
   first=names[site%len(names)];second=names[(site+1)%len(names)]
   donors.append([first] if profile=='single' and site%2==0 else [first,second])
  cases.append((prefix+'_'+str(n),donors,profiles))
cases += [('three_six',[["A"]]*6,['single']*6),('three_zero',[[]],['reference'])]

def run(cmd,cwd,env=None):return subprocess.run(list(map(str,cmd)),cwd=cwd,env=env,capture_output=True,text=True,timeout=120)
def ok(cmd,d,label,env=None):
 r=run(cmd,d,env);(d/(label+'.stderr')).write_text(r.stderr);assert r.returncode==0,(label,r.stderr[-4000:]);return r.stdout

def java(tool,d,label,*args):return ok(['java','-XX:-UsePerfData','-Xmx512m','-jar',J,tool,'-R','ref.fa',*args],d,label)
def rows(path):return [l for l in path.read_text().splitlines() if not l.startswith('#')]
def parse(line):
 f=line.split('\t');info=dict(v.split('=',1) for v in f[7].split(';')) if f[7]!='.' else {}
 return dict(base=f[:7],info=info,format=f[8],samples=[dict(zip(f[8].split(':'),s.split(':'))) for s in f[9:]])
def hashes(d):return {n:hashlib.sha256((d/n).read_bytes()).hexdigest() for n in ['ref.fa','original.g.vcf','original.vcf']+[x+suf for x in names for suf in ['.bam','.g.vcf']]}
O.mkdir(parents=True,exist_ok=False);manifest={}
rng=random.Random(128019);genome=''.join(rng.choice('ACGT') for _ in range(2000))
for label,contributors,profiles in cases:
 names=list('ABC' if label.startswith('three') else 'ABCD' if label.startswith('four') else 'ABCDE')
 if label in manifest:continue
 d=O/label;d.mkdir();write_reference(d/'ref.fa',[('chr1',genome)],width=60)
 (d/'ref.fa').write_bytes((d/'ref.fa').read_bytes().replace(b'>chr1 synthetic\n',b'>chr1\n',1));(d/'ref.fa.fai').write_text((d/'ref.fa.fai').read_text().replace('\t16\t','\t6\t',1))
 for sample,start in list(zip('ABCDE',[310,340,360,380,400]))[:len(names)]:
  h=header(f'@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:2000\n@RG\tID:r\tSM:{sample}\tPL:ILLUMINA\n',refs=(('chr1',2000),));records=[]
  for site in range(len(profiles)):
   locus=451+250*site;weak=profiles[site]=='trim' and sample==contributors[site][1]
   candidates=[x for x in 'ACGT' if x!=genome[locus-1]]
   for offset in range(2 if weak else {'A':12,'B':10,'C':7,'D':5,'E':3}[sample]):
    for allele in range(2):
     i=(380 if weak else start)+250*site+offset;seq=list(genome[i:i+185]);contributes=sample in contributors[site]
     is_alt=contributes and allele==1
     cigar=((185,0),)
     if is_alt:
      seq[locus-1-i]=candidates[0] if profiles[site]=='single' or sample==contributors[site][0] else candidates[1]
     quality=20 if weak and allele else 40
     encoded=bytearray(record(name=f'r{len(records):03}',flag=(0 if allele else 16) if weak else (16 if offset<(3 if allele else 2) else 0),pos=i,seq=''.join(seq),cigar=cigar,qual=bytes([quality]*len(seq))))
     encoded[13]=40 # BAM core MAPQ byte, after block size/refID/pos and read-name length
     records.append((i,bytes(encoded)))
  for i in [480+250*k+j for k in range(len(profiles)-1) for j in range(12)]:
   seq=genome[i:i+185];records.append((i,record(name=f'bridge{i}',pos=i,seq=seq,cigar=((185,0),),qual=bytes([40]*185))))
  records=[r for _,r in sorted(records,key=lambda x:x[0])]
  (d/(sample+'.bam')).write_bytes(bgzf(h+b''.join(records)))
  ok([PY,'-c','import pysam,sys;pysam.index(sys.argv[1])',sample+'.bam'],d,sample+'-index')
  java('HaplotypeCaller',d,sample,'-ERC','GVCF','-I',sample+'.bam','-L',f'chr1:300-{610+250*(len(profiles)-1)}','-O',sample+'.g.vcf')
 java('CombineGVCFs',d,'original-combine',*[v for sample in names for v in ['-V',sample+'.g.vcf']],'-O','original.g.vcf')
 java('GenotypeGVCFs',d,'original-genotype','-V','original.g.vcf','-O','original.vcf')
 manifest[label]=dict(samples=names,contributors=contributors,profiles=profiles,hashes=hashes(d),original_final=[parse(l) for l in rows(d/'original.vcf')])
(O/'prepared.json').write_text(json.dumps(manifest,indent=2)+'\n')

print(json.dumps({k:v['original_final'] for k,v in manifest.items()},indent=2))
