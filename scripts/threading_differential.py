#!/usr/bin/env python3
"""Unpruned unique-kmer threading and reference reconstruction vs original GATK."""
import hashlib,json,pathlib,random,subprocess
R=pathlib.Path(__file__).resolve().parents[1];W=R/'tests/work/threading';W.mkdir(parents=True,exist_ok=True)
J=R/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar'
assert hashlib.sha256(J.read_bytes()).hexdigest()==json.loads((R/'docs/upstream-lock.json').read_text())['local_jar_sha256']
def run(cmd,data=None):
 p=subprocess.run(list(map(str,cmd)),cwd=R,input=data,text=True,capture_output=True,timeout=180)
 if p.returncode:raise RuntimeError(f'{cmd}: {p.stderr[-5000:]}')
 return p.stdout
run(['java','-XX:-UsePerfData','-m','jdk.compiler/com.sun.tools.javac.Main','-proc:none','-cp',J,'-d',W,R/'tests/oracles/ReadThreadingProbe.java'])
b=run([R/'scripts/cargo-local','build','--release','--locked','--example','read_threading','--message-format=json'])
binary=next(json.loads(x)['executable'] for x in b.splitlines() if json.loads(x).get('executable'))
java=['java','-XX:-UsePerfData','-Xmx512m','-cp',f'{W}:{J}','org.broadinstitute.hellbender.tools.walkers.haplotypecaller.readthreading.ReadThreadingProbe']
def row(k,ref,reads):return f'{k}\t{ref}\t{",".join(reads) if reads else "."}'
cases=[]
for k,ref in [(2,'AACG'),(3,'ACGTAC'),(4,'ACGTTGCA')]:
 for reads in [[],[ref],[ref]*20,[ref[:k]],[ref[:k-1]],[ref[2:]],[ref[1:],ref[2:],ref[:k]]]:cases.append(row(k,ref,reads))
rng=random.Random(470068)
# Position-consistent unique kmers ensure acyclic generated SNP bubbles.
def admissible(k,sequences):
 positions={}
 for seq in sequences:
  seen=set()
  for i in range(len(seq)-k+1):
   w=seq[i:i+k]
   if w in seen or (w in positions and positions[w]!=i):return False
   seen.add(w);positions[w]=i
 return True
for _ in range(220):
 while True:
  k=rng.choice([5,7,10,21,31]);n=rng.randint(max(k+10,40),150);ref=''.join(rng.choices('ACGT',k=n));alt=list(ref)
  for pos in rng.sample(range(k,n-k),min(3,max(1,(n-2*k)//10))) if n>2*k else []:alt[pos]=rng.choice([b for b in 'ACGT' if b!=ref[pos]])
  alt=''.join(alt)
  if admissible(k,[ref,alt]):break
 reads=[ref,alt,alt,ref[k//2:],alt[k//2:],ref[:k],ref[:k-1]]
 rng.shuffle(reads);cases.append(row(k,ref,reads))
# SNP fork/rejoin support depends on encounter order and backward traversal stops at merges.
ref='ACGTTGCACTGATCGATGCTACGA';k=7;alt=ref[:10]+'A'+ref[11:]
assert admissible(k,[ref,alt])
for reads in [[alt,ref[8:]], [ref[8:],alt], [alt,ref[15:]], [alt]*10+[ref[15:]]*5]:cases.append(row(k,ref,reads))
# Disconnected usable sequence is retained by default start-any-unique policy.
cases.append(row(3,'AACGT',['TTGC']))
# Upper individual sequence and read-count boundaries.
while True:
 ref=''.join(rng.choices('ACGT',k=4096))
 if admissible(31,[ref]):break
cases.extend([row(31,ref,[]),row(31,ref,[ref]),row(3,'ACGTAC',['ACGTAC']*1000)])
rows='\n'.join(cases)+'\n';actual=run([binary],rows).splitlines();expected=run(java,rows).splitlines();assert len(actual)==len(expected)==len(cases)
vertices=edges=0
for i,(a,b) in enumerate(zip(actual,expected)):
 assert a==b,(i,cases[i],a[:1000],b[:1000]);f=a.split('\t');assert f[0]==cases[i].split('\t')[1];vertices+=len(f[1].split(','));edges+=len(f[2].split(';'))
invalid=[row(1,'ACGT',[]),row(32,'ACGT',[]),row(3,'ACG',[]),row(2,'ACACA',[]),row(2,'ACGT',['TACG']),row(2,'AACG',['CGTC','GTCG']),row(3,'ACNT',[]),row(3,'ACGT',['acgt']),row(3,'ACGTAC',['AAAAA']),row(3,'ACGTAC',['ACGTAC']*1001),row(31,ref+'A',[]),row(31,ref,[ref]*24),'bad','3\tACGT\t.', '\n'.join([row(3,'ACGTAC',[])]*1001),'x'*(8*1024*1024+1)]
# The valid smallest reference is removed from rejection list and tested positively.
small=invalid.pop(13);assert run([binary],small+'\n')==run(java,small+'\n')
for bad in invalid:
 p=subprocess.run([binary],input=cases[0]+'\n'+bad+'\n',text=True,capture_output=True);assert p.returncode==2 and not p.stdout,(bad[:100],p.returncode,p.stdout[:100])
report={'stage':68,'exact_graph_profiles':len(cases)+1,'compared_vertices':vertices+2,'compared_edges':edges+1,'rejection_output_protection_cases':len(invalid),'scope':'reference-first, unit counts, one anonymous sample, unique per-sequence kmers, acyclic, default start and backward counting; unpruned sequence graph, not haplotypes or calls'}
(R/'docs/threading-results.json').write_text(json.dumps(report,indent=2)+'\n');print(json.dumps(report,indent=2))
