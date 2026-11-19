#!/usr/bin/env python3
"""Synthetic SNP-only preassembly evidence vs pinned original GATK methods."""
import hashlib,json,math,pathlib,random,subprocess
from bam_fixtures import TEXT,header,bgzf,record
from fasta_fixtures import write_reference
ROOT=pathlib.Path(__file__).resolve().parents[1]
WORK=ROOT/'tests/work/activity-evidence';WORK.mkdir(parents=True,exist_ok=True)
JAR=ROOT/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar'
assert hashlib.sha256(JAR.read_bytes()).hexdigest()=='882e180707e0e6887885853fc486fa54098620fe9a80bdcdaaa655c7e3861365'
def run(cmd,data=None):
 p=subprocess.run([str(x) for x in cmd],input=data,text=True,capture_output=True,cwd=ROOT)
 if p.returncode:raise RuntimeError(f'{cmd}: {p.stderr[-6000:]}')
 return p.stdout
run(['java','-XX:-UsePerfData','-m','jdk.compiler/com.sun.tools.javac.Main','-proc:none','-cp',JAR,'-d',WORK,ROOT/'tests/oracles/ActivityEvidenceProbe.java'])
build=run([ROOT/'scripts/cargo-local','build','--release','--locked','--examples','--bins','--message-format=json'])
artifacts=[json.loads(x) for x in build.splitlines()]
probe=next(x['executable'] for x in artifacts if x.get('executable') and x['target']['name']=='activity_evidence')
cli=next(x['executable'] for x in artifacts if x.get('executable') and x['target']['kind']==['bin'])
java=['java','-XX:-UsePerfData','-Xmx512m','-cp',f'{WORK}:{JAR}','org.broadinstitute.hellbender.tools.walkers.haplotypecaller.ActivityEvidenceProbe']
def row(ref,bases,qs,p=2,m=20):return f'{ref}\t{bases or "."}\t{",".join(map(str,qs)) or "."}\t{p}\t{m}\n'
maximum=0.0
comparisons=0
def compare(a,b):
 global maximum,comparisons
 a=a.splitlines();b=b.splitlines();assert len(a)==len(b),(len(a),len(b))
 for x,y in zip(a,b):
  x=x.split('\t');y=y.split('\t');assert x[:2]==y[:2],(x,y)
  xs=list(map(float,x[2].split(',')));ys=list(map(float,y[2].split(',')));assert len(xs)==len(ys)
  for u,v in zip(xs,ys):
   assert math.isfinite(u) and math.isfinite(v)
   d=abs(u-v);maximum=max(maximum,d);assert d<=1e-9,(u,v,d)
  comparisons+=1
cases=[]
for p in range(1,9):
 for q in range(128):
  for base in 'ACN':cases.append(row('A',base,[q],p,(0,6,20,127)[q%4]))
 for ref in 'ACGTN':cases.append(row(ref,'',[],p,20))
rng=random.Random(470066)
for _ in range(700):
 n=rng.randrange(1,250);cases.append(row(rng.choice('ACGTN'),''.join(rng.choices('ACGTN',k=n)),[rng.randrange(128) for _ in range(n)],rng.randrange(1,9),rng.choice([0,6,20,40,127])))
cases.append(row('A','AC'*5000,[30]*10000,8,20))
data=''.join(cases);compare(run([probe],data),run(java,data))
invalid=['A\tA\t.\t2\t20\n',row('R','A',[30]),row('A','R',[30]),row('A','A',[128]),row('A','A',[255]),row('A','A',[30],0),row('A','A',[30],9),row('A','A',[30],2,128),row('A','A'*10001,[30]*10001),'bad\n',row('A','',[])*10001,row('A','A'*10000,[30]*10000)*101,'x'*(8*1024*1024+1)]
for bad in invalid:
 p=subprocess.run([probe],input=row('A','A',[30])+bad,text=True,capture_output=True)
 assert p.returncode==2 and not p.stdout,(p.returncode,p.stdout[:100])
refseq='ACGT'*250;ref=WORK/'ref.fa';write_reference(ref,[('chr1',refseq)])
records=[]
for i in range(30):
 start=9+i;seq=list(refseq[start:start+20])
 for j in range(20):
  if (i+j)%7==0:seq[j]='ACGT'[('ACGT'.index(seq[j])+1)%4]
 records.append(record(name=f'r{i}',pos=start,flag=16 if i%2 else 0,seq=''.join(seq),cigar=((20,0),),qual=bytes([0,19,20,21,30,40,60,93,10,25]*2)))
pipeline=[]
for chunk in (17,60000):
 bam=WORK/f'synthetic-{chunk}.bam';bam.write_bytes(bgzf(header(TEXT.replace('SO:unsorted','SO:coordinate'))+b''.join(records),chunk))
 rust=WORK/f'rust-{chunk}.txt';original=WORK/f'gatk-{chunk}.txt'
 run([cli,'Pileup','-I',bam,'-R',ref,'-O',rust])
 run(['java','-XX:-UsePerfData','-jar',JAR,'Pileup','-I',bam,'-R',ref,'-O',original])
 assert rust.read_bytes()==original.read_bytes()
 loci={}
 for line in rust.read_text().splitlines():
  f=line.split();loci[int(f[1])]=(f[3],[ord(q)-33 for q in f[4]])
 evidence=''.join(row(refseq[pos-1],*loci.get(pos,('',[]))) for pos in range(1,81))
 compare(run([probe],evidence),run(java+[bam,ref]))
 pipeline.append({'bgzf_chunk':chunk,'loci':80,'bam_sha256':hashlib.sha256(bam.read_bytes()).hexdigest(),'pileup_byte_identical':True})
report={'stage':66,'upstream':'GATK 4.7.0.0','synthetic_snp_profiles':len(cases),'pipeline':pipeline,'compared_loci':comparisons,'max_abs_log10_error':maximum,'tolerance':1e-9,'output_protection_cases':len(invalid),'reference_sha256':hashlib.sha256(ref.read_bytes()).hexdigest(),'scope':'SNP-only M CIGAR, unit alternate weight, preassembly non-flow likelihood evidence; no activity posterior or calls'}
(ROOT/'docs/activity-evidence-results.json').write_text(json.dumps(report,indent=2)+'\n')
print(json.dumps(report,indent=2))
