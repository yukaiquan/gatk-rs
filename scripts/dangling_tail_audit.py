#!/usr/bin/env python3
"""Original graph recovery comparison, synthetic counterexamples, baseline graphs."""
import argparse,hashlib,json,pathlib,random,subprocess
R=pathlib.Path(__file__).resolve().parents[1];p=argparse.ArgumentParser();p.add_argument('--out',type=pathlib.Path,required=True);p.add_argument('--paired',type=pathlib.Path,required=True);a=p.parse_args();W=a.out.resolve();W.mkdir(parents=True,exist_ok=False);J=R/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar'
assert hashlib.sha256(J.read_bytes()).hexdigest()==json.loads((R/'docs/upstream-lock.json').read_text())['local_jar_sha256']
def run(cmd,data=None):return subprocess.run(list(map(str,cmd)),input=data,text=True,capture_output=True,timeout=180)
def ok(cmd,data=None):
 q=run(cmd,data);assert q.returncode==0,q.stderr[-2000:];return q.stdout.strip()
compiler=['java','-XX:-UsePerfData','-m','jdk.compiler/com.sun.tools.javac.Main','-proc:none','-cp',J,'-d',W,R/'tests/oracles/AssemblyPathsProbe.java'];ok(compiler)
java=['java','-XX:-UsePerfData','-cp',f'{W}:{J}','org.broadinstitute.hellbender.tools.walkers.haplotypecaller.readthreading.AssemblyPathsProbe'];rust=[R/'target/debug/examples/assembly_paths'];rng=random.Random(47006923);cases=[]
def row(k,r,reads):return f'{k}\t{r}\t{",".join(reads) if reads else "."}\t0'
# Independent random references: anchor, allele, downstream evidence and k vary.
for k in [7,11,15]:
 for seed in range(4):
  while True:
   ref=''.join(rng.choices('ACGT',k=170));pos=rng.randrange(40,80);alt=ref[:pos]+rng.choice([b for b in 'ACGT' if b!=ref[pos]])+ref[pos+1:]
   if all(len(set(s[i:i+k] for i in range(len(s)-k+1)))==len(s)-k+1 for s in [ref,alt]):break
  for tail in [0,1,2,3,4,6,k-1,k,k+1]:
   reads=[ref[15:pos+tail+1]]*2+[alt[15:pos+tail+1]]*3
   cases.append({'name':f'k{k}-seed{seed}-tail{tail}','input':row(k,ref,reads)})
# Actual shared diagnostic assembly and trimmed-scoring inputs, not allele hints.
ref=''.join(x for x in (R/'tests/work/rust-cohort-v1/n3_c2/ref.fa').read_text().splitlines() if not x.startswith('>'))
for file in sorted(a.paired.glob('*.trace')):
 ls=[x.split('\t') for x in file.read_text().splitlines()];regions=[x for x in ls if x[0]=='REGION' and x[-1]=='1'];assert len(regions)==1
 region=regions[0];reads=[x[5] for x in ls if x[0]=='ATTACH'];cases.append({'name':file.stem+'-full','input':row(15,ref[int(region[3])-1:int(region[4])],reads)})
 win=next(x for x in ls if x[0]=='WINDOW');reads=[x[5] for x in ls if x[0]=='READ'];cases.append({'name':file.stem+'-trim','input':row(15,win[4],reads)})
payload='\n'.join(c['input'] for c in cases)+'\n'
originals=ok(java+['tails'],payload).splitlines();befores=ok(java,payload).splitlines();assert len(originals)==len(befores)==len(cases)
results=[];rejected=[];maxerr=0
for c,original,before in zip(cases,originals,befores):
 q=run(rust+['--tails'],c['input']+'\n')
 if q.returncode:
  assert q.returncode==2 and not q.stdout and 'gapped dangling tail alignment unsupported' in q.stderr,(c,q.stderr)
  rejected.append({**c,'error':q.stderr.strip(),'original':original});continue
 aa=q.stdout.strip().split('\t');bb=original.split('\t');assert aa[:2]==bb[:2],(c['name'],'graph mismatch',aa[:2],bb[:2])
 paths=lambda s:{k:float(v) for k,v in (x.rsplit(',',1) for x in s.split(';'))}
 ap,bp=paths(aa[2]),paths(bb[2]);assert ap.keys()==bp.keys(),c
 err=max(abs(ap[k]-bp[k]) for k in ap);maxerr=max(maxerr,err);assert err<1e-12,(c,err)
 before=before.split('\t');newedges=sorted(set(aa[1].split(';'))-set(before[1].split(';')))
 results.append({**c,'original':original,'rust':q.stdout.strip(),'added_edges':newedges,'candidate_count':len(ap)})
# Explicit unsupported recovery shapes, independently observed original behavior.
ref=next(c['input'].split('\t')[1] for c in cases if c['name'].startswith('k15-'))
base=ref[15:70];ins=ref[15:60]+'ACGT'+ref[60:70];delete=ref[15:60]+ref[64:74]
variant=list(ref);variant[55]=next(b for b in 'ACGT' if b!=variant[55]);v=''.join(variant)
w=list(v);w[60]=next(b for b in 'ACGT' if b!=w[60]);w=''.join(w)
negative=[('insertion',row(15,ref,[base]*2+[ins]*3)),('deletion',row(15,ref,[base]*2+[delete]*3)),('nonreference-fork',row(15,ref,[v[15:68]]*3+[w[15:68]]*3))]
unsupported=[]
for name,source in negative:
 original=ok(java+['tails'],source+'\n');q=run(rust+['--tails'],source+'\n');assert q.returncode==2 and not q.stdout,(name,q.returncode,q.stderr)
 q2=run(rust+['--tails'],cases[-1]['input']+'\n'+source+'\n');assert q2.returncode==2 and not q2.stdout
 unsupported.append({'name':name,'input':source,'original':original,'error':q.stderr.strip(),'late_failure_empty_stdout':True})
q=run(rust+['--tails'],cases[0]['input'][:-1]+'1\n');assert q.returncode==2 and not q.stdout
# Explicit repeat and invalid batches cannot emit a successful prefix.
for bad in ['15\t'+'A'*80+'\t.\t0','bad']:
 q=run(rust+['--tails'],cases[0]['input']+'\n'+bad+'\n');assert q.returncode==2 and not q.stdout
report={'jar_sha256':hashlib.sha256(J.read_bytes()).hexdigest(),'unsupported':unsupported,'matched':results,'rejected':rejected,'max_score_error':maxerr,'score_tolerance':1e-12,'output_guards':2};(W/'results.json').write_text(json.dumps(report,indent=2)+'\n');print('matched',len(results),'restricted refusals',len(rejected),'max score error',maxerr)
