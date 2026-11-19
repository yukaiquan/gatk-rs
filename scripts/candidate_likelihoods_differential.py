#!/usr/bin/env python3
"""Synthetic original graph candidates -> original EXACT PairHMM matrix oracle."""
import hashlib,json,math,pathlib,random,subprocess
R=pathlib.Path(__file__).resolve().parents[1];W=R/'tests/work/candidate-likelihoods';W.mkdir(parents=True,exist_ok=True)
J=R/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar'
assert hashlib.sha256(J.read_bytes()).hexdigest()==json.loads((R/'docs/upstream-lock.json').read_text())['local_jar_sha256']
def run(cmd,data=None):
 p=subprocess.run(list(map(str,cmd)),cwd=R,input=data,text=True,capture_output=True,timeout=240)
 if p.returncode:raise RuntimeError(f'{cmd}: {p.stderr[-5000:]}')
 return p.stdout
run(['java','-XX:-UsePerfData','-m','jdk.compiler/com.sun.tools.javac.Main','-proc:none','-cp',J,'-d',W,R/'tests/oracles/AssemblyPathsProbe.java',R/'tests/oracles/PairHMMProbe.java'])
def java(cls):return ['java','-XX:-UsePerfData','-Xmx512m','-cp',f'{W}:{J}','org.broadinstitute.hellbender.'+cls]
graph_java=java('tools.walkers.haplotypecaller.readthreading.AssemblyPathsProbe');hmm_java=java('utils.pairhmm.PairHMMProbe')
b=run([R/'scripts/cargo-local','build','--release','--locked','--example','candidate_likelihoods','--message-format=json'])
binary=next(json.loads(x)['executable'] for x in b.splitlines() if json.loads(x).get('executable'))
def header(k,ref,segments,t=0):return f'{k}\t{ref}\t{",".join(segments) if segments else "."}\t{t}'
def read(b,q=30,i=40,d=40,g=10):
 def qs(x):return ','.join(map(str,[x]*len(b) if isinstance(x,int) else x))
 return '\t'.join([b,*map(qs,[q,i,d,g])])
def payload(h,reads):return h+'\n'+'\n'.join(reads)+'\n'
def admissible(k,seqs):
 positions={}
 for s in seqs:
  seen=set()
  for i in range(len(s)-k+1):
   w=s[i:i+k]
   if w in seen or (w in positions and positions[w]!=i):return False
   seen.add(w);positions[w]=i
 return True
rng=random.Random(470070);cases=[]
base=header(3,'AACGTTGC',['AACATTGC'])
cases.extend([(base,[read('AACG'),read('AACA'),read('N',0)]),(base,[read('AACA'),read('AACG'),read('AACG')]),(header(3,'AACGTTGC',['AACATTGC']*4),[read('AACG'),read('AACA')]),(base,[read('AACGG'),read('ACT'),read('TTGC',254,127,127,127)]),(base,[read('N')]*128)])
for _ in range(55):
 while True:
  k=7;n=rng.randrange(45,90);ref=''.join(rng.choices('ACGT',k=n));alts=[]
  for pos in [10,n//2,n-10]:
   a=list(ref);a[pos]=rng.choice([b for b in 'ACGT' if b!=a[pos]]);alts.append(''.join(a))
  if admissible(k,[ref,*alts]):break
 segments=[ref]+[a for a in alts for _ in range(rng.randrange(1,4))]
 rr=[]
 for s in [ref[5:25],alts[0][5:25],ref[12:30]+'N',ref[15:35]]:
  rr.append(read(s,[rng.randrange(255) for _ in s],*[ [rng.randrange(128) for _ in s] for _ in range(3)]))
 cases.append((header(k,ref,segments,rng.choice([0,2,4])),rr))
# Complete 256-row, 16-column matrix exactly reaches the 4096-pair limit.
def bubbles(n):
 k=9
 while True:
  ref=''.join(rng.choices('ACGT',k=40*n+40));alts=[]
  for pos in range(30,30+40*n,40):
   a=list(ref);a[pos]='ACGT'[('ACGT'.index(a[pos])+1)%4];alts.append(''.join(a))
  if admissible(k,[ref,*alts]):return header(k,ref,alts)
large=bubbles(8);cases.append((large,[read('ACGTN'[i%5],20+i) for i in range(16)]))
# Simple insertion/deletion candidates are scored as strings, without alignment claims.
ref='AACGTTGCACTGATCGATGCTACGA'
cases.append((header(7,ref,[ref[:11]+'A'+ref[11:]]*2),[read(ref[5:20]),read(ref[5:11]+'A'+ref[11:20])]))
cases.append((header(7,ref,[ref[:11]+ref[12:]]*2),[read(ref[5:20]),read(ref[5:11]+ref[12:20])]))
original_graph=run(graph_java,'\n'.join(h for h,_ in cases)+'\n').splitlines();assert len(original_graph)==len(cases)
pairs=[];addresses=[];matrices=[];scores_error=0.;near_order=0;total_cells=0
for number,((h,reads),g) in enumerate(zip(cases,original_graph)):
 expected=[s.rsplit(',',1) for s in g.split('\t')[2].split(';')];expected_scores={s:float(v) for s,v in expected}
 out=run([binary],payload(h,reads)).splitlines();meta=out[0].split('\t');assert meta[:3]==['reads',str(len(reads)),'cells']
 actual={};order=[]
 for line in out[1:]:
  seq,score,values=line.split('\t');assert seq not in actual;actual[seq]=list(map(float,values.split(',')));order.append(seq);assert len(actual[seq])==len(reads)
  scores_error=max(scores_error,abs(float(score)-expected_scores[seq]));assert abs(float(score)-expected_scores[seq])<1e-12
 assert actual.keys()==expected_scores.keys();assert h.split('\t')[1] in actual
 near_order+=order!=[s for s,_ in expected]
 cells=sum(len(s) for s in actual)*sum(len(r.split('\t')[0]) for r in reads);assert int(meta[3])==cells;total_cells+=cells
 matrices.append(actual)
 for seq,_ in expected:
  for j,r in enumerate(reads):pairs.append(seq+'\t'+r);addresses.append((number,seq,j))
maxerr=0.;zeros=0
for start in range(0,len(pairs),2000):
 result=run(hmm_java,'\n'.join(pairs[start:start+2000])+'\n').splitlines();assert len(result)==len(pairs[start:start+2000])
 for expected,(n,seq,j) in zip(result,addresses[start:start+2000]):
  expected=float(expected);observed=matrices[n][seq][j]
  if expected==-math.inf:assert observed==-math.inf;zeros+=1
  else:assert math.isfinite(observed);error=abs(expected-observed);maxerr=max(maxerr,error);assert error<1e-10,(n,seq,j,expected,observed)
# Stable column identity, duplicate observations, and graph support is not a prior.
for seq in matrices[0]:
 assert matrices[0][seq][0]==matrices[1][seq][1]==matrices[1][seq][2]==matrices[2][seq][0]
 assert matrices[0][seq][1]==matrices[1][seq][0]==matrices[2][seq][1]
# These fail before any partial matrix is printed; all arrays are explicit.
while True:
 long=''.join(rng.choices('ACGT',k=4095))
 if admissible(31,[long]):break
oversize_candidates=header(31,long,[long[:1000]+'A'+long[1000:],long[:2000]+'C'+long[2000:]])
bad=[base+'\n',payload(base,[read('A')]*129),payload(base,[read('a')]),payload(base,['A\t30,30\t40\t40\t10']),payload(base,[read('A'),read('C',255)]),payload(base,[read('A',30,128)]),payload(base,[read('A',30,40,128)]),payload(base,[read('A',30,40,40,128)]),payload(large,[read('A')]*17),payload(header(31,long,[]),[read('A'*1000)]),payload(header(31,long[:3000],[]),[read('A'*900)]*8),payload(oversize_candidates,[read('A')]),payload(bubbles(9),[read('A')]),payload(header(2,'ACACA',[]),[read('A')]),'bad\n','x'*(8*1024*1024+1)]
reasons={8:'matrix exceeds 4096 pairs',9:'matrix pair exceeds PairHMM cell budget',10:'matrix exceeds 20 million cells',11:'candidate exceeds PairHMM sequence limit',12:'require 1..256 reference-endpoint paths',13:'repeated kmer'}
for i,data in enumerate(bad):
 p=subprocess.run([binary],input=data,text=True,capture_output=True);assert p.returncode==2 and not p.stdout,(p.returncode,p.stdout[:100],p.stderr[:100])
 if i in reasons:assert reasons[i] in p.stderr,(i,p.stderr)
report={'stage':70,'matrix_profiles':len(cases),'likelihood_entries':len(pairs),'cells':total_cells,'zero_probability_entries':zeros,'max_absolute_log10_error':maxerr,'likelihood_tolerance':1e-10,'max_graph_score_error':scores_error,'candidate_order_difference_profiles':near_order,'max_pair_boundary':4096,'rejection_output_protection_cases':len(bad),'scope':'synthetic graph candidates to raw EXACT PairHMM with explicit prepared qualities; no full caller normalization/filtering or genotyping'}
(R/'docs/candidate-likelihoods-results.json').write_text(json.dumps(report,indent=2)+'\n');print(json.dumps(report,indent=2))
