#!/usr/bin/env python3
"""Fixed-chain pruning and complete bounded candidate paths vs original classes."""
import hashlib,json,pathlib,random,subprocess
R=pathlib.Path(__file__).resolve().parents[1];W=R/'tests/work/assembly-paths';W.mkdir(parents=True,exist_ok=True)
J=R/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar'
assert hashlib.sha256(J.read_bytes()).hexdigest()==json.loads((R/'docs/upstream-lock.json').read_text())['local_jar_sha256']
def run(cmd,data=None):
 p=subprocess.run(list(map(str,cmd)),cwd=R,input=data,text=True,capture_output=True,timeout=180)
 if p.returncode:raise RuntimeError(f'{cmd}: {p.stderr[-5000:]}')
 return p.stdout
run(['java','-XX:-UsePerfData','-m','jdk.compiler/com.sun.tools.javac.Main','-proc:none','-cp',J,'-d',W,R/'tests/oracles/AssemblyPathsProbe.java'])
b=run([R/'scripts/cargo-local','build','--release','--locked','--example','assembly_paths','--message-format=json'])
binary=next(json.loads(x)['executable'] for x in b.splitlines() if json.loads(x).get('executable'))
java=['java','-XX:-UsePerfData','-Xmx512m','-cp',f'{W}:{J}','org.broadinstitute.hellbender.tools.walkers.haplotypecaller.readthreading.AssemblyPathsProbe']
def row(k,ref,reads,t):return f'{k}\t{ref}\t{",".join(reads) if reads else "."}\t{t}'
def admissible(k,seqs):
 positions={}
 for seq in seqs:
  seen=set()
  for i in range(len(seq)-k+1):
   w=seq[i:i+k]
   if w in seen or (w in positions and positions[w]!=i):return False
   seen.add(w);positions[w]=i
 return True
rng=random.Random(470069);cases=[]
for t in [0,1,2,3,10,1000000]:
 cases.extend([row(3,'ACGTAC',[],t),row(3,'AACGT',['TTGC'],t),row(3,'ACGTAC',['ACG','GTAC'],t)])
cases.extend([row(3,'AACGT',['AACGTTGC'],1000000),row(3,'AACGTTGC',['AACATTGC'],0),row(3,'AACGTTGC',['AACATTGC']*2,0)])
for _ in range(80):
 while True:
  k=rng.choice([5,7,11]);n=rng.randint(50,110);ref=''.join(rng.choices('ACGT',k=n));alts=[]
  for pos in [k+2,n//2,n-k-3]:
   alt=list(ref);alt[pos]=rng.choice([x for x in 'ACGT' if x!=alt[pos]]);alts.append(''.join(alt))
  if admissible(k,[ref,*alts]):break
 reads=[ref]*rng.randrange(3)
 for alt in alts:reads.extend([alt]*rng.randrange(1,5))
 # A short interior read adds backward/partial support, exercising whole-chain max semantics.
 reads.extend([alts[0][k+1:2*k+4]]*3);rng.shuffle(reads)
 for t in [0,2,4,7,1000000]:cases.append(row(k,ref,reads,t))
# Independent bubbles give exactly 2**n paths; all have equal branch support.
def bubbles(count):
 k=9;n=40*count+40
 while True:
  ref=''.join(rng.choices('ACGT',k=n));alts=[]
  for pos in range(30,30+40*count,40):
   a=list(ref);a[pos]='ACGT'[('ACGT'.index(a[pos])+1)%4];alts.append(''.join(a))
  if admissible(k,[ref,*alts]):break
 return k,ref,alts
k,ref,alts=bubbles(8);cases.append(row(k,ref,alts,0))
# Dead-end branches enter the outgoing denominator but are not candidate endpoints.
k,ref,alts=bubbles(1);cases.append(row(k,ref,[alts[0][:-15]],0))
# Both an insertion and deletion are tested only as raw graph paths, not aligned calls.
k,ref,alts=bubbles(1)
for alt in [ref[:30]+'A'+ref[30:],ref[:30]+ref[31:]]:
 if all(len(set(s[i:i+k] for i in range(len(s)-k+1)))==len(s)-k+1 for s in [ref,alt]):cases.append(row(k,ref,[alt]*3,2))
maxerr=0.;pathcount=0;multi=0;near_tie_order_differences=0
# Bound each developer batch independently of the number of test cases.
for offset in range(0,len(cases),100):
 group=cases[offset:offset+100];payload='\n'.join(group)+'\n';actual=run([binary],payload).splitlines();expected=run(java,payload).splitlines();assert len(actual)==len(expected)==len(group)
 for source,a,b in zip(group,actual,expected):
  aa=a.split('\t');bb=b.split('\t');assert aa[:2]==bb[:2],(source,a[:500],b[:500])
  ap=[x.rsplit(',',1) for x in aa[2].split(';')];bp=[x.rsplit(',',1) for x in bb[2].split(';')]
  am={x:float(y) for x,y in ap};bm={x:float(y) for x,y in bp};assert len(am)==len(ap)==len(bm)==len(bp) and am.keys()==bm.keys(),(source,ap,bp)
  assert source.split('\t')[1] in am
  for x in am:d=abs(am[x]-bm[x]);maxerr=max(maxerr,d);assert d<1e-12,(x,am[x],bm[x])
  if [x[0] for x in ap]!=[x[0] for x in bp]:
   near_tie_order_differences+=1
   for i,(x,_) in enumerate(ap):
    for y,_ in ap[i+1:]:assert bm[x]>=bm[y]-1e-12,(source,x,y,bm[x],bm[y])
  pathcount+=len(ap);multi+=len(ap)>1
# The complete path budget fails explicitly; original oracle confirms >=257 paths.
k,ref,alts=bubbles(9);over=row(k,ref,alts,0);original=run(java,over+'\n');assert len(original.strip().split('\t')[2].split(';'))==257
invalid=[over,row(2,'AACG',['CGTC','GTCG'],2),row(2,'ACACA',[],2),row(3,'ACGTAC',[],-1),row(3,'ACGTAC',[],1000001),'bad',row(3,'ACGTAC',[],2)+'\nbad','x'*(8*1024*1024+1),'\n'.join([cases[0]]*1001)]
for bad in invalid:
 p=subprocess.run([binary],input=cases[0]+'\n'+bad+'\n',text=True,capture_output=True);assert p.returncode==2 and not p.stdout,(p.returncode,p.stdout[:100])
report={'stage':69,'profiles':len(cases),'candidate_paths':pathcount,'multiple_candidate_profiles':multi,'max_abs_score_error':maxerr,'score_tolerance':1e-12,'near_tie_order_difference_profiles':near_tie_order_differences,'candidate_limit_verified':256,'over_limit_oracle_paths':257,'rejection_output_protection_cases':len(invalid),'scope':'fixed threshold, one-sample unique-kmer DAG, complete bounded reference-endpoint paths; no adaptive pruning or full assembly'}
(R/'docs/assembly-paths-results.json').write_text(json.dumps(report,indent=2)+'\n');print(json.dumps(report,indent=2))
