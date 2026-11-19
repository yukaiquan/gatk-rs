#!/usr/bin/env python3
"""Original BandPassActivityProfile forced flush including AssemblyRegion padding."""
import hashlib,itertools,json,math,pathlib,random,subprocess
root=pathlib.Path(__file__).resolve().parents[1];w=root/'tests/work/activity-regions';w.mkdir(parents=True,exist_ok=True)
jar=root/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar';jh=hashlib.file_digest(jar.open('rb'),'sha256').hexdigest();assert jh==json.loads((root/'docs/upstream-lock.json').read_text())['local_jar_sha256']
subprocess.run(['java','-XX:-UsePerfData','-m','jdk.compiler/com.sun.tools.javac.Main','-proc:none','-cp',str(jar),'-d',str(w),str(root/'tests/oracles/ActivityRegionsProbe.java')],check=True)
java=['java','-XX:-UsePerfData','-Xmx512m','-cp',str(w)+':'+str(jar),'org.broadinstitute.hellbender.utils.activityprofile.ActivityRegionsProbe']
b=subprocess.run([str(root/'scripts/cargo-local'),'build','--release','--locked','--example','activity_regions','--message-format=json'],capture_output=True,text=True,check=True);binary=next(json.loads(x)['executable'] for x in b.stdout.splitlines() if json.loads(x).get('executable'))
def row(p,start=1,contig=1000,radius=0,sigma=17,adaptive=True,threshold=.1,minimum=2,maximum=5,padding=3):return '\t'.join(map(str,[start,contig,radius,sigma,str(adaptive).lower(),threshold,minimum,maximum,padding,','.join(map(str,p))]))
groups={'binary_boundaries':[],'local_minima':[],'padding_and_thresholds':[],'smoothed_seeded':[],'long_profiles':[]}
for bits in itertools.product([0,1],repeat=7):
 for minimum,maximum in [(1,1),(1,3),(2,5),(5,5)]:groups['binary_boundaries'].append(row(bits,minimum=minimum,maximum=maximum))
patterns=[[.9,.4,.9,.4,.9,.9,.9],[.9,.4,.4,.9,.3,.9,.9],[.9,.8,.7,.6,.5,.4,.3],[.3,.4,.5,.6,.7,.8,.9],[.9]*12,[.5,.4,.5,.3,.5,.2,.5,.1],[.9,.3,.4,.2,.5,.2,.6,.9]]
for p in patterns:
 for maximum in range(1,len(p)+1):
  for minimum in [1,maximum]:groups['local_minima'].append(row(p,minimum=minimum,maximum=maximum,threshold=.05))
for threshold in [0,.002,.1,.5,1]:
 p=[math.nextafter(threshold,0),threshold,math.nextafter(threshold,1)]*4
 for start,contig in [(1,12),(5,16),(100,1000)]:
  for pad in [0,1,10,1000]:groups['padding_and_thresholds'].append(row(p,start,contig,threshold=threshold,padding=pad))
rng=random.Random(470064)
for _ in range(250):
 n=rng.randrange(1,250);start=rng.randrange(1,1000);maximum=rng.randrange(1,101);p=[rng.choice([0,rng.random(),1]) for _ in range(n)]
 groups['smoothed_seeded'].append(row(p,start,start+n+rng.randrange(100),radius=rng.choice([0,1,10,50]),sigma=rng.choice([.5,1,5,17]),adaptive=rng.choice([True,False]),threshold=rng.choice([.002,.1,.5]),minimum=rng.randint(1,maximum),maximum=maximum,padding=rng.randrange(100)))
groups['long_profiles']=[row([1]*2000,contig=2000,minimum=50,maximum=300,padding=100),row([0]*2000,contig=2000,minimum=50,maximum=300,padding=100),row([0]*100000,contig=100000,minimum=100000,maximum=100000,padding=0),row([0,1],radius=50),row([.5],start=2147483647,contig=2147483647,padding=0)]
report=[]
for name,rows in groups.items():
 payload='\n'.join(rows)+'\n';a=subprocess.run(java,input=payload,text=True,capture_output=True,timeout=180);assert a.returncode==0,a.stderr
 b=subprocess.run([binary],input=payload,text=True,capture_output=True,timeout=180);assert b.returncode==0,b.stderr
 aa=a.stdout.splitlines();bb=b.stdout.splitlines();assert len(aa)==len(bb)==len(rows)
 good=aa==bb;regions=0
 for source,result in zip(rows,bb):
  f=source.split('\t');start=int(f[0]);end=start+len(f[9].split(','))-1;parts=[list(map(int,x.split(','))) for x in result.split(';')];regions+=len(parts)
  assert parts[0][0]==start and parts[-1][1]==end
  assert all(a[1]+1==b[0] for a,b in zip(parts,parts[1:]));assert all(1<=x[2]<=x[0]<=x[1]<=x[3]<=int(f[1]) for x in parts)
 report.append(dict(group=name,profiles=len(rows),regions=regions,all_coordinates_and_flags_exact=good,input_sha256=hashlib.sha256(payload.encode()).hexdigest(),**{'pass':good}));print(name,len(rows),regions,good,flush=True)
 if not good:
  for i,(x,y) in enumerate(zip(aa,bb)):
   if x!=y:print('mismatch',i,rows[i],x,y);break
valid=row([0,.5,1]);bad=[('min_zero',row([1],minimum=0)),('max_zero',row([1],maximum=0)),('min_gt_max',row([0],minimum=6,maximum=5)),('max_budget',row([1],maximum=100001)),('padding_negative',row([1],padding=-1)),('padding_overflow',row([1],start=2147483647,contig=2147483647,padding=1)),('negative_probability',row([-.1])),('nan',row(['NaN'])),('threshold',row([1],threshold=1.1)),('empty',row([])),('outside_contig',row([0,1],start=10,contig=10)),('zero_start',row([0],start=0)),('profile_length',row([0]*100001,contig=100001)),('columns','1\t2'),('radius_budget',row([0],radius=257)),('cut_search_budget',row([v for i in range(10000) for v in [.9,.2+i/100000.0]],contig=20000,minimum=1,maximum=10000))]
safety=[]
for name,payload in bad:
 p=subprocess.run([binary],input=valid+'\n'+payload+'\n',text=True,capture_output=True,timeout=90);safety.append(dict(case=name,exit=p.returncode,no_partial_stdout=not p.stdout,**{'pass':p.returncode==2 and not p.stdout}))
for name,payload in [('bytes','x'*(8*1024*1024+1)),('profile_count',(valid+'\n')*1001),('work',(row([0]*10000,contig=10000,radius=256)+'\n')*8),('output',(row([0,1]*50000,contig=100000,minimum=1,maximum=1)+'\n')*18)]:
 p=subprocess.run([binary],input=payload,text=True,capture_output=True,timeout=90);safety.append(dict(case=name,exit=p.returncode,no_partial_stdout=not p.stdout,**{'pass':p.returncode==2 and not p.stdout}))
(root/'docs/activity-regions-results.json').write_text(json.dumps(dict(baseline='GATK 4.7.0.0 BandPassActivityProfile Type.NONE -> popReadyAssemblyRegions(forceConversion=true)',jar_sha256=jh,cases=report,safety=safety),indent=2)+'\n');assert all(x['pass'] for x in report+safety)
