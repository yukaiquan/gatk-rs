#!/usr/bin/env python3
"""Original AlleleLikelihoods flooring and non-dynamic engine filter, synthetic only."""
import hashlib,json,math,pathlib,random,subprocess
R=pathlib.Path(__file__).resolve().parents[1];W=R/'tests/work/likelihood-postprocess';W.mkdir(parents=True,exist_ok=True)
J=R/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar';assert hashlib.sha256(J.read_bytes()).hexdigest()==json.loads((R/'docs/upstream-lock.json').read_text())['local_jar_sha256']
def run(cmd,data=None):
 p=subprocess.run(list(map(str,cmd)),cwd=R,input=data,text=True,capture_output=True,timeout=240)
 if p.returncode:raise RuntimeError(f'{cmd}: {p.stderr[-5000:]}')
 return p.stdout
run(['java','-XX:-UsePerfData','-m','jdk.compiler/com.sun.tools.javac.Main','-proc:none','-cp',J,'-d',W,R/'tests/oracles/LikelihoodPostprocessProbe.java',R/'tests/oracles/AssemblyPathsProbe.java',R/'tests/oracles/PairHMMProbe.java'])
def java(name):return ['java','-XX:-UsePerfData','-Xmx512m','-cp',f'{W}:{J}','org.broadinstitute.hellbender.'+name]
oracle=java('tools.walkers.haplotypecaller.LikelihoodPostprocessProbe')
b=run([R/'scripts/cargo-local','build','--release','--locked','--examples','--message-format=json']);bins={x['target']['name']:x['executable'] for x in map(json.loads,b.splitlines()) if x.get('executable')};binary=bins['likelihood_postprocess']
def row(m,lens,ref=0,cap=-3.0,sym=True,rate=.02):return '\t'.join([str(ref),str(cap),str(sym).lower(),str(rate),','.join(map(str,lens)) or '.', ';'.join(','.join(map(str,r)) or '.' for r in m)])
profiles=[]
patterns=[[-1.,-20.,-math.inf],[-20.,-1.,-math.inf],[-math.inf]*3,[-4.,math.nextafter(-4.,-math.inf),math.nextafter(-4.,0)],[-8.,math.nextafter(-8.,-math.inf),0.],[-1e308,-1e307,-math.inf]]
for vals in patterns:
 for ref in range(3):
  for cap in [-math.inf,-1e-12,-3.,-1e308]:
   for sym in [False,True]:profiles.append(row([[v]*6 for v in vals],[1,49,50,51,100,4096],ref,cap,sym))
for rate in [0.,math.nextafter(.02,0),.02,math.nextafter(.02,1),1.]:
 for cap in [-math.inf,-3.]:profiles.append(row([[-4.,-8.,-8.,-math.inf,0.]],[50,51,100,100,1],0,cap,False,rate))
profiles.extend([row([[]],[]),row([[],[]],[],1),row([[-1.]*128 for _ in range(32)],[100]*128,31)])
rng=random.Random(470071)
for _ in range(400):
 a=rng.randrange(1,12);n=rng.randrange(1,30);m=[[rng.choice([-math.inf,-rng.random()*30]) for _ in range(n)] for _ in range(a)];profiles.append(row(m,[rng.randrange(1,4097) for _ in range(n)],rng.randrange(a),rng.choice([-math.inf,-.1,-3.,-4.5,-100.]),rng.choice([True,False]),rng.choice([0.,.01,.02,.1,1.])))
def compare(actual,expected):
 aa=actual.splitlines();bb=expected.splitlines();assert len(aa)==len(bb)
 for a,b in zip(aa,bb):
  a=a.split('\t');b=b.split('\t');assert a[:2]==b[:2],(a[:2],b[:2])
  for x,y in zip(a[2:],b[2:]):
   xs=x.split(';');ys=y.split(';');assert len(xs)==len(ys)
   for u,v in zip(xs,ys):
    if u=='.' or v=='.':assert u==v
    else:assert list(map(float,u.split(',')))==list(map(float,v.split(','))),(u,v)
for offset in range(0,len(profiles),150):
 data='\n'.join(profiles[offset:offset+150])+'\n';actual=run([binary],data);expected=run(oracle,data);compare(actual,expected);compare(actual,run(oracle+['untagged'],data))
# Strict original-component pipeline: original graph -> original EXACT pairs -> original postprocess.
ref='AACGTTGCACTGATCGATGCTACGA';alt=ref[:11]+'A'+ref[12:];head=f'7\t{ref}\t{alt},{alt}\t0'
def read(s,q=30):return '\t'.join([s,','.join([str(q)]*len(s)),','.join(['40']*len(s)),','.join(['40']*len(s)),','.join(['10']*len(s))])
reads=[read(ref[5:20]),read(alt[5:20]),read('CCCCCCCCCCCCCCCCCCCC'),read('N',0),read(ref[5:20])];payload=head+'\n'+'\n'.join(reads)+'\n'
graph=run(java('tools.walkers.haplotypecaller.readthreading.AssemblyPathsProbe'),head+'\n').strip().split('\t')[2];candidates=[x.rsplit(',',1)[0] for x in graph.split(';')]
pair_rows=[s+'\t'+r for s in candidates for r in reads];values=list(map(float,run(java('utils.pairhmm.PairHMMProbe'),'\n'.join(pair_rows)+'\n').splitlines()));matrix=[values[i*len(reads):(i+1)*len(reads)] for i in range(len(candidates))];lengths=[len(r.split('\t')[0]) for r in reads]
flow=0
for cap in [-math.inf,-3.,-.1]:
 for sym in [True,False]:
  for rate in [0.,.02,1.]:
   result=run([bins['candidate_likelihoods'],'--fixed-postprocess',cap,str(sym).lower(),rate],payload).splitlines();expected=run(oracle,row(matrix,lengths,candidates.index(ref),cap,sym,rate)+'\n').strip().split('\t')
   assert result[1].split('\t')[1]==expected[0];assert result[2].split('\t')[1]==expected[1]
   observed={}
   for line in result[3:]:s,score,vals=line.split('\t');observed[s]=[] if not vals else list(map(float,vals.split(',')))
   assert observed.keys()==set(candidates)
   for s,raw in zip(candidates,expected[3].split(';')):
    xs=[] if raw=='.' else list(map(float,raw.split(',')));assert len(xs)==len(observed[s])
    for a,b in zip(xs,observed[s]):assert a==b or abs(a-b)<1e-10
   flow+=1
bad=[row([[-1.]], [1],cap=0.),row([[-1.]],[1],cap=math.nan),row([[math.nan]],[1]),row([[math.inf]],[1]),row([[.1]],[1]),row([[-1.]],[0]),row([[-1.]],[4097]),row([[-1.]],[],0),row([[-1.]],[1],ref=1),row([[-1.]],[1],rate=-.01),row([[-1.]],[1],rate=1.1),row([[-1.]],[1],rate=math.nan),row([[-1.]*128 for _ in range(33)],[1]*128),row([[-1.] for _ in range(257)],[1]),'bad','x'*(8*1024*1024+1)]
for badrow in bad:
 p=subprocess.run([binary],input=profiles[0]+'\n'+badrow+'\n',text=True,capture_output=True);assert p.returncode==2 and not p.stdout
for args in [['--fixed-postprocess','0','true','.02'],['--fixed-postprocess','-3','true','nan'],['--dynamic-postprocess']]:
 p=subprocess.run([bins['candidate_likelihoods'],*args],input=payload,text=True,capture_output=True);assert p.returncode==2 and not p.stdout
report={'stage':71,'original_matrix_profiles':len(profiles),'tagged_and_untagged_oracle_modes':2,'exact_normalized_values_and_column_indices':True,'composed_candidate_pairhmm_profiles':flow,'matrix_rejections':len(bad),'pipeline_rejections':3,'scope':'single-sample likelihood flooring and non-dynamic capped fixed-error filtering, explicit qualified lengths; no full caller'}
(R/'docs/likelihood-postprocess-results.json').write_text(json.dumps(report,indent=2)+'\n');print(json.dumps(report,indent=2))
