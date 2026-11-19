#!/usr/bin/env python3
"""Ordinary-state Gaussian activity filtering compared directly with pinned GATK."""
import hashlib,json,math,pathlib,random,subprocess
root=pathlib.Path(__file__).resolve().parents[1];w=root/'tests/work/activity';w.mkdir(parents=True,exist_ok=True)
jar=root/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar';jh=hashlib.file_digest(jar.open('rb'),'sha256').hexdigest();assert jh==json.loads((root/'docs/upstream-lock.json').read_text())['local_jar_sha256']
subprocess.run(['java','-XX:-UsePerfData','-m','jdk.compiler/com.sun.tools.javac.Main','-proc:none','-cp',str(jar),'-d',str(w),str(root/'tests/oracles/ActivityProbe.java')],check=True)
java=['java','-XX:-UsePerfData','-Xmx512m','-cp',str(w)+':'+str(jar),'org.broadinstitute.hellbender.utils.activityprofile.ActivityProbe']
b=subprocess.run([str(root/'scripts/cargo-local'),'build','--release','--locked','--example','activity','--message-format=json'],capture_output=True,text=True,check=True);binary=next(json.loads(x)['executable'] for x in b.stdout.splitlines() if json.loads(x).get('executable'))
def row(p,start=1,contig=1000,radius=50,sigma=17,adaptive=True,threshold=.002):return '\t'.join(map(str,[start,contig,radius,sigma,str(adaptive).lower(),threshold,','.join(map(str,p))]))
groups={'kernels':[],'edge_and_tail':[],'seeded':[],'threshold_boundaries':[],'maximum_profiles':[]}
for radius in [0,1,2,10,50,100,256]:
 for sigma in [1e-6,.01,.5,1,3,17,50,1e3,1e6]:
  for adaptive in [True,False]:groups['kernels'].append(row([1.0],radius=radius,sigma=sigma,adaptive=adaptive))
for p in [[0],[1],[0,0,0],[1,0,0],[0,0,1],[.1,.9,0,1,0],[1]*50,[0.0]*50,[1e-300,0,1e-200]]:
 for start,contig in [(1,1000),(20,1000),(1,len(p)),(1000-len(p)+1,1000)]:groups['edge_and_tail'].append(row(p,start,contig))
rng=random.Random(470063)
for _ in range(200):
 n=rng.randrange(1,200);start=rng.randrange(1,1000);p=[rng.choice([0,rng.random(),1]) for _ in range(n)]
 groups['seeded'].append(row(p,start,start+n+rng.randrange(100),rng.randrange(100),rng.choice([.1,.5,1,5,17,30,100]),rng.choice([True,False]),rng.choice([0,.002,.1,.5,1])))
for t in [0,.002,.5,1]:
 p=[x for x in [math.nextafter(t,0),t,math.nextafter(t,1)] if 0<=x<=1];groups['threshold_boundaries'].append(row(p,radius=0,threshold=t))
groups['maximum_profiles']=[row([0]*100000,contig=100000,radius=0),row([0.0]*10000+[1.0]+[0.0]*9999,contig=20000),row([.5],start=2147483647,contig=2147483647)]
report=[]
for name,rows in groups.items():
 payload='\n'.join(rows)+'\n';a=subprocess.run(java,input=payload,text=True,capture_output=True,timeout=180);assert a.returncode==0,a.stderr
 b=subprocess.run([binary],input=payload,text=True,capture_output=True,timeout=180);assert b.returncode==0,b.stderr
 aa=a.stdout.splitlines();bb=b.stdout.splitlines();assert len(aa)==len(bb)==len(rows)
 err=0;exact=True;points=0
 for x,y in zip(aa,bb):
  x=x.split('\t');y=y.split('\t');exact &= x[0]==y[0] and x[3]==y[3]
  for field in [1,2]:
   u=list(map(float,x[field].split(',')));v=list(map(float,y[field].split(',')));exact &= len(u)==len(v);points+=len(u)
   for s,t in zip(u,v):
    assert math.isfinite(s) and math.isfinite(t);err=max(err,abs(s-t))
 good=exact and err<=1e-12;report.append(dict(group=name,profiles=len(rows),numeric_values=points,radii_lengths_flags_exact=exact,max_absolute_error=err,input_sha256=hashlib.sha256(payload.encode()).hexdigest(),**{'pass':good}));print(name,len(rows),good,err,flush=True)
 if not exact:
  for i,(x,y) in enumerate(zip(aa,bb)):
   if x.split('\t')[0]!=y.split('\t')[0] or x.split('\t')[3]!=y.split('\t')[3]:print('mismatch',i,x[:100],y[:100]);break
valid=row([0,.5,1]);bad=[('negative',row([-.1])),('greater_than_one',row([1.1])),('nan',row(['NaN'])),('infinity',row(['inf'])),('sigma_zero',row([.1],sigma=0)),('sigma_nan',row([.1],sigma='NaN')),('sigma_small',row([.1],sigma=1e-7)),('sigma_large',row([.1],sigma=1e7)),('radius',row([.1],radius=257)),('zero_start',row([.1],start=0)),('outside_contig',row([.1,.2],start=10,contig=10)),('contig_overflow',row([.1],contig=2147483648)),('threshold',row([.1],threshold=1.1)),('empty',row([])),('input_length',row([0]*100001,contig=100001,radius=0)),('work_budget',row([0]*100000,contig=100000,radius=256)),('bad_bool',valid.replace('true','yes')),('columns','1\t2')]
safety=[]
for name,payload in bad:
 p=subprocess.run([binary],input=valid+'\n'+payload+'\n',text=True,capture_output=True,timeout=90);safety.append(dict(case=name,exit=p.returncode,no_partial_stdout=not p.stdout,**{'pass':p.returncode==2 and not p.stdout}))
for name,payload in [('bytes','x'*(8*1024*1024+1)),('profile_count',(valid+'\n')*1001),('output_bytes',(row([0]*100000,contig=100000,radius=0)+'\n')*18),('aggregate_work',(row([0]*10000,contig=10000,radius=256)+'\n')*8)]:
 p=subprocess.run([binary],input=payload,text=True,capture_output=True,timeout=90);safety.append(dict(case=name,exit=p.returncode,no_partial_stdout=not p.stdout,**{'pass':p.returncode==2 and not p.stdout}))
(root/'docs/activity-results.json').write_text(json.dumps(dict(baseline='GATK 4.7.0.0 BandPassActivityProfile Type.NONE unflushed state array; flags are strict threshold comparisons, not assembly regions',jar_sha256=jh,cases=report,safety=safety),indent=2,allow_nan=False)+'\n');assert all(x['pass'] for x in report+safety)
