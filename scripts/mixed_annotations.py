#!/usr/bin/env python3
"""Independent GQ/AD oracle and replay of complete-command trace matrices."""
import json,pathlib,subprocess,random,math,hashlib
R=pathlib.Path(__file__).resolve().parents[1];W=R/'tests/work/mixed-annotations';W.mkdir(parents=True,exist_ok=True);J=R/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar'
assert hashlib.sha256(J.read_bytes()).hexdigest()==json.loads((R/'docs/upstream-lock.json').read_text())['local_jar_sha256']
def proc(cmd,data=None):return subprocess.run(list(map(str,cmd)),cwd=R,input=data,text=True,capture_output=True,timeout=240)
def run(cmd,data=None):
 p=proc(cmd,data);assert p.returncode==0,p.stderr;return p.stdout
run(['java','-XX:-UsePerfData','-m','jdk.compiler/com.sun.tools.javac.Main','-proc:none','-cp',J,'-d',W,R/'tests/oracles/MixedSiteProbe.java'])
native=[R/'target/release/examples/multi_site_genotype','--mixed-events','--annotations'];oracle=['java','-XX:-UsePerfData','-Xmx512m','-cp',f'{W}:{J}','org.broadinstitute.hellbender.tools.walkers.haplotypecaller.MixedSiteProbe','--annotations']
def payload(ref,haps,m,start=101):return '\t'.join(['chr1',str(start),'15',ref,','.join(haps),';'.join(','.join(map(str,r)) for r in m)])+'\n'
def check(data):
 a=run(native,data).strip();b=run(oracle,data).strip();aa=a.split('|');bb=b.split('|');assert len(aa)==len(bb)
 for x,y in zip(aa,bb):
  x=x.split('\t');y=y.split('\t');assert len(x)==len(y)==8;assert x[:2]==y[:2] and x[4:]==y[4:],(x,y)
 return a
rng=random.Random(470090);ref=''.join(rng.choice('ACGT') for _ in range(81));alt=ref[:30]+('C' if ref[30]!='C' else 'G')+ref[31:]
profiles=[]
for diff in [0.,math.nextafter(.2,0),.2,math.nextafter(.2,1),.201,.01,.049,.05,.051,.099,.1,.101,1.,10.,100.]:
 for n in [1,2,20]:
  for reverse in [False,True]:
   m=[[0.]*n,[-diff]*n]
   if reverse:m=m[::-1]
   profiles.append((f'threshold-{diff}-{n}-{reverse}',m))
for i in range(100):
 n=rng.randrange(1,32);profiles.append((f'random-{i}',[[-rng.random()*20 for _ in range(n)] for _ in range(2)]))
results=[]
# One batch; Java oracle still independently annotates each site.
data=''.join(payload(ref,[ref,alt],m) for _,m in profiles);aa=run(native,data).splitlines();bb=run(oracle,data).splitlines();plain=run(native[:2],data).splitlines();assert ['\t'.join(x.split('\t')[:6]) for x in aa]==plain;assert len(aa)==len(bb)==len(profiles)
for (name,m),a,b in zip(profiles,aa,bb):
 x=a.split('\t');y=b.split('\t');assert x[:2]==y[:2] and x[4:]==y[4:]
 results.append({'case':name,'matrix':m,'GT':x[5],'PL':x[4],'GQ_uncapped':x[6],'AD':None if x[7]=='.' else x[7]})
invalid=[]
for name,m in [('all_impossible',[[-float('inf')],[-float('inf')]]),('annotation_GQ_overflow',[[0.]*128,[-1e8]*128])]:
 # Overflow may or may not exceed range for homozygous likelihoods; use balanced extreme evidence instead.
 if name=='annotation_GQ_overflow':m=[[0.]*64+[-1e8]*64,[-1e8]*64+[0.]*64]
 p=proc(native,payload(ref,[ref,alt],m));assert p.returncode==2 and not p.stdout,(name,p)
 q=proc(native,payload(ref,[ref,alt],[[0.],[-1.]])+payload(ref,[ref,alt],m));assert q.returncode==2 and not q.stdout
 invalid.append({'case':name,'error':p.stderr.strip(),'late_stdout_empty':True})
trace=R/'docs/mixed-pl-trace-results.json';flows=[]
if trace.exists():
 for p in json.loads(trace.read_text())['profiles']:
  for c in p['commands']:
   if 'trace' not in c:continue
   t=c['trace'];text=check(payload(t['reference'],t['haplotypes'],t['normalization']['normalized'],t['reference_start']));records=[]
   for row in text.split('|'):
    f=row.split('\t');e=f[0].split(',');key=':'.join([e[0],e[1],e[3],e[4]]);original=c['vcf_records'].get(key,{})
    got={'FORMAT/GT':f[5],'FORMAT/PL':f[4],'FORMAT/GQ':str(min(99,int(f[6])))}
    if f[7]!='.':got['FORMAT/AD']=f[7]
    records.append({'site':key,'GQ_uncapped':int(f[6]),'fields':{k:{'original':original.get(k),'component':v,'equal':original.get(k)==v} for k,v in got.items()}})
   flows.append({'case':p['case'],'mode':c['mode'],'records':records})
summary={'stage':90,'original_component_profiles':len(profiles),'profiles':results,'invalid_cases':invalid,'full_trace_annotation_comparisons':flows,'scope':'biallelic called-site AD counts only informative likelihood evidence (>0.2); no-call AD absent; GQ computed from unrounded GL, VCF comparison capped at 99; not a mixed BAM caller'}
(R/'docs/mixed-annotation-results.json').write_text(json.dumps(summary,indent=2)+'\n');print(len(profiles),'original component profiles;',len(flows),'full-command trace replays')
