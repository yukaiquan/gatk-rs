#!/usr/bin/env python3
"""Fresh original whole-row/reader checks, Rust-only producer and honest joint boundary."""
import argparse,hashlib,json,pathlib,subprocess,random,concurrent.futures
import pysam
from bam_fixtures import header,record,bgzf
from fasta_fixtures import write_reference
R=pathlib.Path(__file__).resolve().parents[1]
p=argparse.ArgumentParser();p.add_argument('--out',required=True,type=pathlib.Path);p.add_argument('--prepared',required=True,type=pathlib.Path);p.add_argument('--boundary',required=True,type=pathlib.Path);a=p.parse_args()
O=a.out.resolve();O.mkdir(parents=True,exist_ok=False);F=a.prepared.resolve();B=a.boundary.resolve()
J=R/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar';pin=json.loads((R/'docs/upstream-lock.json').read_text())['local_jar_sha256'];assert hashlib.sha256(J.read_bytes()).hexdigest()==pin
EX=R/'target/debug/examples/isolated_snp_gvcf_dev';PROBE=R/'target/debug/examples/isolated_snp_annotations_probe';REF=R/'target/debug/examples/reference_only_bam_dev';JOINT=R/'target/debug/examples/native_cohort_many_dev'
def run(cmd,data=None,rust=False):return subprocess.run(list(map(str,cmd)),input=data,text=True,capture_output=True,env={'PATH':''} if rust else None,timeout=180)
def ok(cmd,data=None,rust=False):
 q=run(cmd,data,rust);assert q.returncode==0,(cmd,q.stderr[-3000:]);return q.stdout
def java(tool,*args):return ok(['java','-XX:-UsePerfData','-Xmx512m','-jar',J,tool,*args])
def rows(path):return [l for l in path.read_text().splitlines() if not l.startswith('#')]
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def snapshot():return {str(p.relative_to(O)):sha(p) for p in O.rglob('*') if p.is_file()}
guards=[]
def reject(name,cmd):
 before=snapshot();q=run(cmd,rust=True);assert q.returncode==2 and not q.stdout and snapshot()==before,(name,q.returncode,q.stderr);guards.append({'case':name,'error':q.stderr.strip()})
# Original API: tie, direction and normal-approximation boundaries.
ok(['java','-XX:-UsePerfData','-m','jdk.compiler/com.sun.tools.javac.Main','-proc:none','-cp',J,'-d',O,R/'tests/oracles/RankSumProbe.java'])
rng=random.Random(20261124);ranks=[([40]*12,[40]*12),(list(range(10)),list(range(10,20))),([1]*10,[2]*3),([2]*3,[1]*10)]
for i in range(128):ranks.append(([rng.randrange(1+i%30) for _ in range(10+i%24)],[rng.randrange(1+i%30) for _ in range(1+i%20)]))
strings=[','.join(map(str,x))+';'+','.join(map(str,y)) for x,y in ranks]
original=ok(['java','-XX:-UsePerfData','-cp',str(O)+':'+str(J),'RankSumProbe'],'\n'.join(strings)+'\n').splitlines();rank_results=[]
for s,j in zip(strings,original):
 r=ok([PROBE,'rank',*s.split(';')],rust=True).strip();assert r==j,(s,r,j);rank_results.append({'input':s,'z':j})
print('RankSum',len(rank_results),'exact',flush=True)
# Fresh full original commands on frozen original inputs plus independently varied read geometry/MQ.
cases=[]
for name in ['balanced24','balanced20','ref_heavy','alt_heavy','mapq60','mixed_strands','other_context']:
 cases.append((name,F/name/'reads.bam',F/name/'ref.fa'))
for name,variable_mq,reverse_positions in [('mq_by_allele',True,False),('alt_earlier',False,False),('alt_later',False,True)]:
 d=O/name;d.mkdir();rng=random.Random(710701);ref=''.join(rng.choice('ACGT') for _ in range(1600));write_reference(d/'ref.fa',[('chr1',ref)]);reads=[]
 for allele in range(2):
  start,end=(360,650) if variable_mq else ((350,620) if bool(allele)^reverse_positions else (390,680))
  for i in range(12):
   seq=list(ref[start:end])
   if allele:seq[499-start]='ACGT'[('ACGT'.index(seq[499-start])+1)%4]
   b=bytearray(record(name=f'r{allele}_{i}',pos=start,seq=''.join(seq),cigar=((end-start,0),),flag=16 if i%3==0 else 0,qual=bytes([40]*len(seq))));b[13]=60 if variable_mq and allele else 40;reads.append((start,bytes(b)))
 h=header('@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:1600\n@RG\tID:r\tSM:sample\tPL:ILLUMINA\n',refs=(('chr1',1600),));bam=d/'reads.bam';bam.write_bytes(bgzf(h+b''.join(b for _,b in sorted(reads,key=lambda x:x[0])),47));pysam.index(str(bam));cases.append((name,bam,d/'ref.fa'))
for sample in ['A','B']:cases.append(('edge_'+sample,B/(sample+'.bam'),B/'ref.fa'))
def check_case(case):
 name,bam,ref=case;d=O/name;d.mkdir(exist_ok=True);before={str(p):sha(p) for p in [bam,ref]};original=d/'original.g.vcf';dest=d/'rust.g.vcf'
 java('HaplotypeCaller','-R',ref,'-I',bam,'-L','chr1:301-750','-ERC','GVCF','-O',original)
 ok([EX,bam,ref,'chr1:301-750',dest],rust=True);assert rows(dest)==rows(original),(name,rows(dest),rows(original))
 # Independent VCF reader + full original downstream genotyping from each file.
 with pysam.VariantFile(str(dest)) as reader:
  decoded=list(reader);assert len(decoded)==len(rows(dest));assert list(reader.header.samples)
 for source,label in [(original,'original'),(dest,'rust')]:java('GenotypeGVCFs','-R',ref,'-V',source,'-O',d/(label+'.vcf'))
 assert rows(d/'original.vcf')==rows(d/'rust.vcf'),name
 assert before=={str(p):sha(p) for p in [bam,ref]}
 print(name,'all gVCF and downstream rows exact',flush=True)
 return {'case':name,'input_hashes':before,'original_gvcf_rows':rows(original),'rust_gvcf_rows':rows(dest),'downstream_rows':rows(d/'rust.vcf'),'rust_source':'gatk-rust-isolated-snp-development'}
with concurrent.futures.ThreadPoolExecutor(max_workers=2) as pool:results=list(pool.map(check_case,cases))
# Publication checks exercise the actual entry; all calculations precede publication.
bam=F/'balanced24'/'reads.bam';ref=F/'balanced24'/'ref.fa';interval='chr1:301-750'
for name,b,f,iv in [('low8',F/'low8'/'reads.bam',F/'low8'/'ref.fa',interval),('badinterval',bam,ref,'chr1:0-750'),('lateendpoint',bam,ref,'chr1:301-640'),('missing',O/'absent.bam',ref,interval)]:
 for exists in [False,True]:
  dest=O/(name+str(exists)+'.g.vcf')
  if exists:dest.write_text('preserve\n')
  reject(name+str(exists),[EX,b,f,iv,dest])
for suffix in ['.vcf','.g.vcf.gz','.gvcf','-']:
 reject('suffix'+suffix,[EX,bam,ref,interval,O/('bad'+suffix)])
for suffix in ['','.idx','.tbi','.csi']:
 dest=O/('conflict'+suffix.replace('.','')+'.g.vcf');pathlib.Path(str(dest)+suffix).write_text('preserve\n');reject('conflict'+suffix,[EX,bam,ref,interval,dest])
reject('missingparent',[EX,bam,ref,interval,O/'missingparent'/'new.g.vcf'])
dest=O/'directory.g.vcf';dest.mkdir();reject('directory',[EX,bam,ref,interval,dest])
bad=O/'truncated.bam';bad.write_bytes(bam.read_bytes()[:100]);reject('truncated',[EX,bad,ref,interval,O/'truncated.g.vcf'])
for name,mutate in [('second_mismatch',lambda r:setattr(r,'query_sequence',r.query_sequence[:20]+('A' if r.query_sequence[20]!='A' else 'C')+r.query_sequence[21:])),('q39',lambda r:setattr(r,'query_qualities',[39]*r.query_length)),('paired',lambda r:setattr(r,'flag',r.flag|1))]:
 bad=O/(name+'.bam')
 with pysam.AlignmentFile(str(bam),'rb') as src, pysam.AlignmentFile(str(bad),'wb',header=src.header) as dst:
  records=list(src)
  for i,r in enumerate(records):
   if i==len(records)-1:
    qualities=r.query_qualities;mutate(r)
    if name=='second_mismatch':r.query_qualities=qualities
   dst.write(r)
 reject(name,[EX,bad,ref,interval,O/(name+'.g.vcf')])
# Explicit three-Rust-producer trial. Reference-only caller is kept MAPQ60-only;
# C is a separately labeled synthetic MAPQ60 derivative, never overwritten native data.
d=O/'joint_boundary';d.mkdir();c=d/'C.bam'
with pysam.AlignmentFile(str(B/'C.bam'),'rb') as src,pysam.AlignmentFile(str(c),'wb',header=src.header) as dst:
 for r in src:r.mapping_quality=60;dst.write(r)
pysam.index(str(c));cg=d/'C.g.vcf';ok([REF,'blocks',c,B/'ref.fa','chr1',301,750,cg],rust=True)
java('HaplotypeCaller','-R',B/'ref.fa','-I',c,'-L',interval,'-ERC','GVCF','-O',d/'original_C.g.vcf');assert rows(cg)==rows(d/'original_C.g.vcf')
args=[JOINT,'joint-mixed',B/'ref.fa',d/'final.vcf',O/'edge_A'/'rust.g.vcf',O/'edge_B'/'rust.g.vcf',cg];reject('rust_joint_schema_boundary',args)
report={'jar_sha256':pin,'rank_sum':rank_results,'native':results,'guards':guards,'joint_boundary':{'rust_producers':3,'reference_C_derivative':'MAPQ40 to60, original input preserved','reference_rows_exact':True,'error':guards[-1]['error'],'full_rust_joint_open':False},'scope':'complete bounded SNP GVCF data rows and truthful Rust headers; original Java only oracle; full Rust joint schema remains closed'}
(O/'results.json').write_text(json.dumps(report,indent=2)+'\n');print('PASS',len(results),'native',len(rank_results),'RankSum',len(guards),'guards')
