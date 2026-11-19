#!/usr/bin/env python3
"""Pinned HQ-clip propagation, band-pass accumulation and forced regions."""
import hashlib,json,math,pathlib,random,subprocess
root=pathlib.Path(__file__).resolve().parents[1];w=root/'tests/work/activity-hq';w.mkdir(parents=True,exist_ok=True)
jar=root/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar';jh=hashlib.file_digest(jar.open('rb'),'sha256').hexdigest();assert jh==json.loads((root/'docs/upstream-lock.json').read_text())['local_jar_sha256']
subprocess.run(['java','-XX:-UsePerfData','-m','jdk.compiler/com.sun.tools.javac.Main','-proc:none','-cp',str(jar),'-d',str(w),str(root/'tests/oracles/ActivityHqProbe.java')],check=True)
java=['java','-XX:-UsePerfData','-Xmx512m','-cp',str(w)+':'+str(jar),'org.broadinstitute.hellbender.utils.activityprofile.ActivityHqProbe']
b=subprocess.run([str(root/'scripts/cargo-local'),'build','--release','--locked','--example','activity_hq','--message-format=json'],capture_output=True,text=True,check=True);binary=next(json.loads(x)['executable'] for x in b.stdout.splitlines() if json.loads(x).get('executable'))
def row(p,clips,start=1,contig=100,radius=2,sigma=1,adaptive=True,prop=3,threshold=.002):return '\t'.join(map(str,[start,contig,radius,sigma,str(adaptive).lower(),threshold,','.join(map(str,p)),prop,','.join(map(str,clips))]))
groups={'extent_caps_and_contig_edges':[],'mixed_seeded':[],'zero_and_none':[]}
for extent in [0,.5,1,1.9,3,3.75,100,2147483647]:
 for prop in [0,3,100]:
  for radius in [0,2,50]:
   for start in [1,50,100]:groups['extent_caps_and_contig_edges'].append(row([.5],[extent],start=start,radius=radius,sigma=17,prop=prop))
rng=random.Random(470065)
for _ in range(150):
 n=rng.randrange(1,31);p=[rng.choice([0,.5,1,rng.random()]) for _ in range(n)];clips=[rng.choice(['.',0,1,3,10,100]) for _ in p]
 groups['mixed_seeded'].append(row(p,clips,start=rng.randrange(1,50),contig=100,radius=rng.choice([0,1,10]),sigma=rng.choice([.1,1,5,17]),adaptive=rng.choice([True,False]),prop=rng.randrange(21),threshold=rng.choice([0,.002,.1,.5,1])))
for p in [[0],[0,0,0],[1,0,1],[.1,.5,1]]:
 for clips in [['.']*len(p),[0]*len(p),[100]*len(p)]:groups['zero_and_none'].append(row(p,clips))
report=[]
for name,rows in groups.items():
 aa=[];bb=[]
 for batch in [rows[i:i+20] for i in range(0,len(rows),20)]:
  payload='\n'.join(batch)+'\n';a=subprocess.run(java,input=payload,text=True,capture_output=True,timeout=90);assert a.returncode==0,a.stderr
  b=subprocess.run([binary],input=payload,text=True,capture_output=True,timeout=90);assert b.returncode==0,b.stderr;aa.extend(a.stdout.splitlines());bb.extend(b.stdout.splitlines())
 assert len(aa)==len(bb)==len(rows);error=0;exact=True;maximum=0
 for x,y in zip(aa,bb):
  x=x.split('\t');y=y.split('\t');exact &= x[0]==y[0] and x[3:]==y[3:]
  for k in [1,2]:
   u=list(map(float,x[k].split(',')));v=list(map(float,y[k].split(',')));exact &= len(u)==len(v)
   for a,b in zip(u,v):assert math.isfinite(a) and math.isfinite(b);error=max(error,abs(a-b))
   if k==2:maximum=max(maximum,max(v))
 good=exact and error<=1e-11;report.append(dict(group=name,profiles=len(rows),radii_lengths_flags_regions_exact=exact,max_absolute_error=error,max_output_probability=maximum,input_sha256=hashlib.sha256(('\n'.join(rows)+'\n').encode()).hexdigest(),**{'pass':good}));print(name,len(rows),good,error,maximum,flush=True)
valid=row([.5],[1]);bad=[('metadata_length',row([.5,.1],[1])),('negative_extent',row([.5],[-1])),('extent_overflow',row([.5],[2147483648])),('extent_nan',row([.5],['NaN'])),('extent_inf',row([.5],['inf'])),('propagation_limit',row([.5],[1],prop=1001)),('work_limit',row([.5]*500,[1000]*500,contig=10000,radius=50,prop=1000)),('nan',row(['NaN'],[1])),('bad_span',row([.5,.5],[1,1],start=100)),('columns','1\t2')]
safety=[]
for name,payload in bad:
 p=subprocess.run([binary],input=valid+'\n'+payload+'\n',text=True,capture_output=True,timeout=90);safety.append(dict(case=name,exit=p.returncode,no_partial_stdout=not p.stdout,**{'pass':p.returncode==2 and not p.stdout}))
(root/'docs/activity-hq-results.json').write_text(json.dumps(dict(baseline='GATK 4.7.0.0 numeric HIGH_QUALITY_SOFT_CLIPS states -> BandPassActivityProfile -> forced regions',jar_sha256=jh,cases=report,safety=safety),indent=2)+'\n');assert all(x['pass'] for x in report+safety)
