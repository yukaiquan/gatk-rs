#!/usr/bin/env python3
"""Original PL/AF posterior and composed synthetic SNP-to-region comparisons."""
import hashlib,json,math,pathlib,random,subprocess
ROOT=pathlib.Path(__file__).resolve().parents[1];W=ROOT/'tests/work/activity-posterior';W.mkdir(parents=True,exist_ok=True)
JAR=ROOT/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar'
assert hashlib.sha256(JAR.read_bytes()).hexdigest()==json.loads((ROOT/'docs/upstream-lock.json').read_text())['local_jar_sha256']
def run(cmd,data=None):
 p=subprocess.run(list(map(str,cmd)),cwd=ROOT,input=data,text=True,capture_output=True,timeout=180)
 if p.returncode:raise RuntimeError(f'{cmd}: {p.stderr[-5000:]}')
 return p.stdout
names=['ActivityPosteriorProbe','ActivityEvidenceProbe','ActivityProbe','ActivityRegionsProbe']
run(['java','-XX:-UsePerfData','-m','jdk.compiler/com.sun.tools.javac.Main','-proc:none','-cp',JAR,'-d',W,*[ROOT/f'tests/oracles/{n}.java' for n in names]])
def java(name):return ['java','-XX:-UsePerfData','-Xmx512m','-cp',f'{W}:{JAR}','org.broadinstitute.hellbender.'+('tools.walkers.haplotypecaller.' if name in names[:2] else 'utils.activityprofile.')+name]
build=run([ROOT/'scripts/cargo-local','build','--release','--locked','--examples','--bins','--message-format=json'])
art=[json.loads(x) for x in build.splitlines()];bins={x['target']['name']:x['executable'] for x in art if x.get('executable')}
probe=bins['activity_posterior'];pipeline=bins['snp_activity_regions']
cases=[]
for ref in range(101):
 for alt in range(101):cases.append([-ref/10,0,-alt/10])
for p in range(2,9):
 for best in range(1,p+1):
  for ref in range(101):
   gl=[-100.0]*(p+1);gl[0]=-ref/10;gl[best]=0.;cases.append(gl)
 for q in [0.,.05,.15,.25,1.05,3.05,1000000.0]:
  for v in [math.nextafter(q,0),q,math.nextafter(q,math.inf)]:
   if v<=1000000:cases.append([-v]+[0.]*p)
 cases.extend([[0.]*(p+1),[-1000000.]*(p+1),[-1000000.]+[0.]*p])
rng=random.Random(470067)
for _ in range(1000):cases.append([-rng.random()*100 for _ in range(rng.randrange(3,10))])
data=''.join(','.join(map(str,r))+'\n' for r in cases)
a=run([probe],data).splitlines();b=run(java(names[0]),data).splitlines();assert len(a)==len(b)==len(cases)
maxerr=0.;zero=0;nonzero=0
for x,y in zip(a,b):
 x=x.split('\t');y=y.split('\t');assert x[0]==y[0],(x,y)
 u,v=float(x[1]),float(y[1]);assert (u==0)==(v==0),(x,y);d=abs(u-v);maxerr=max(maxerr,d);assert d<1e-12,(x,y,d)
 zero+=u==0;nonzero+=u!=0
invalid=['0,0','0,'*9+'0','0,nan,0','0,inf,0','0,-inf,0','0,1,0','0,-1000001,0','invalid','0,0,0\n'*100001,'x'*(8*1024*1024+1)]
for s in invalid:
 p=subprocess.run([probe],input='0,0,0\n'+s,text=True,capture_output=True);assert p.returncode==2 and not p.stdout
# Full ordinary-state chain: independent original likelihoods -> original PL/posterior
# -> original band-pass profile -> original forced regions. No read-derived HQ clips.
profiles=[]
def validate_profile(rows,ploidy=2,start=1,contig=1000,minq=20,original_gl=None):
 global maxerr
 payload=''.join('\t'.join(r)+'\n' for r in rows)
 out=run([pipeline,start,contig,ploidy,minq],payload).splitlines();assert len(out)==3
 if original_gl is None:
  evidence=''.join('\t'.join(r+[str(max(ploidy,2)),str(minq)])+'\n' for r in rows)
  original_gl=[x.split('\t')[2] for x in run(java(names[1]),evidence).splitlines()]
 post=run(java(names[0]),'\n'.join(original_gl)+'\n').splitlines();prob=[float(x.split('\t')[1]) for x in post]
 raw=list(map(float,out[0].split(',')));assert len(raw)==len(prob)
 for x,y in zip(raw,prob):assert abs(x-y)<1e-12 and (x==0)==(y==0);maxerr=max(maxerr,abs(x-y))
 params=[str(start),str(contig),'50','17','true','0.002']
 ps=','.join(map(str,prob));smoothed=run(java(names[2]),'\t'.join(params+[ps])+'\n').strip().split('\t')[2]
 xs=list(map(float,out[1].split(',')));ys=list(map(float,smoothed.split(',')));assert len(xs)==len(ys)
 for x,y in zip(xs,ys):assert abs(x-y)<1e-11
 regions=run(java(names[3]),'\t'.join(params+['50','300','100',ps])+'\n').strip();assert out[2]==regions,(out[2],regions)
 profiles.append({'loci':len(rows),'requested_ploidy':ploidy,'start':start,'contig_length':contig,'regions':len(regions.split(';')),'active_loci':sum(x>0 for x in prob),'geometry_exact':True})
empty=['A','.','.'];ref=['A','AAAA','40,40,40,40'];alt=['A','CCCC','40,40,40,40'];weak=['A','AC','20,20']
for rows,p,start,contig in [( [empty]*80,2,1,80),([ref]*80,2,1,80),([alt]*700,2,1,700),([ref]*100+[alt]*10+[ref]*100+[alt]*400+[empty]*90,2,50,800),([weak]*80,2,1,80),([alt]*40+[ref]*40,1,1,80),([alt]*40+[ref]*40,8,100,179)]:validate_profile(rows,p,start,contig)
# Rerun the earlier reproducible synthetic BAM/FASTA evidence fixture generator.
run(['python3',ROOT/'scripts/activity_evidence_differential.py'])
EW=ROOT/'tests/work/activity-evidence'
for chunk in (17,60000):
 loci={}
 for line in (EW/f'rust-{chunk}.txt').read_text().splitlines():
  f=line.split();loci[int(f[1])]=[f[2],f[3],','.join(str(ord(q)-33) for q in f[4])]
 rows=[loci.get(pos,['ACGT'[(pos-1)%4],'.','.']) for pos in range(1,81)]
 original_gl=[x.split('\t')[2] for x in run(java(names[1])+[EW/f'synthetic-{chunk}.bam',EW/'ref.fa']).splitlines()]
 validate_profile(rows,original_gl=original_gl)
# Pipeline output protection, coordinate and domain rejection.
safety=[('0','1000','2','20','A\tA\t30\n'),('1','1','2','20','A\tA\t30\n'*2),('1','1000','0','20','A\tA\t30\n'),('1','1000','9','20','A\tA\t30\n'),('1','1000','2','128','A\tA\t30\n'),('1','1000','2','20','A\tA\t255\n'),('1','1000','2','20','A\tA\t.\n'),('1','1000','2','20',''),('1','1000','2','20','A\tA\t30\nbad\n'),('1','10001','2','20','A\t.\t.\n'*10001)]
for *args,s in safety:
 p=subprocess.run([pipeline,*args],input=s,text=True,capture_output=True);assert p.returncode==2 and not p.stdout
report={'stage':67,'numerical_profiles':len(cases),'zero_gate_profiles':zero,'nonzero_profiles':nonzero,'max_abs_posterior_error':maxerr,'tolerance':1e-12,'regions_profiles':profiles,'posterior_rejections':len(invalid),'pipeline_rejections':len(safety),'scope':'single-sample SNP default priors, effective discovery ploidy 2..8; ordinary states, forced completion; no variant calls'}
(ROOT/'docs/activity-posterior-results.json').write_text(json.dumps(report,indent=2)+'\n');print(json.dumps(report,indent=2))
