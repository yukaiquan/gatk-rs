#!/usr/bin/env python3
"""Synthetic mixed-event normalization and all-or-error mapping guards."""
import hashlib,json,pathlib,random,subprocess
R=pathlib.Path(__file__).resolve().parents[1];W=R/'tests/work/mixed-event-guards';W.mkdir(parents=True,exist_ok=True)
J=R/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar';assert hashlib.sha256(J.read_bytes()).hexdigest()==json.loads((R/'docs/upstream-lock.json').read_text())['local_jar_sha256']
def proc(cmd,data):return subprocess.run(list(map(str,cmd)),cwd=R,input=data,text=True,capture_output=True,timeout=240)
def run(cmd,data):
 p=proc(cmd,data);assert p.returncode==0,p.stderr;return p.stdout
run(['java','-XX:-UsePerfData','-m','jdk.compiler/com.sun.tools.javac.Main','-proc:none','-cp',J,'-d',W,R/'tests/oracles/CandidateEventsProbe.java'],'')
java=['java','-XX:-UsePerfData','-Xmx512m','-cp',f'{W}:{J}','org.broadinstitute.hellbender.utils.haplotype.CandidateEventsProbe']
events=R/'target/release/examples/haplotype_events';mapping=R/'target/release/examples/multi_site_genotype'
rng=random.Random(470089);profiles=[]
for i in range(160):
 ref=''.join(rng.choice('ACGT') for _ in range(81));cut=rng.randint(18,60);length=rng.randint(1,4);pos=rng.choice([cut-1,cut-2,cut-8,cut+8]);candidate=list(ref);candidate[pos]='ACGT'[('ACGT'.index(candidate[pos])+1)%4];candidate=''.join(candidate)
 if i%2:candidate=candidate[:cut]+candidate[cut+length:]
 else:candidate=candidate[:cut]+''.join(rng.choice('ACGT') for _ in range(length))+candidate[cut:]
 profiles.append(('random-'+str(i),ref,candidate))
# Repeated bases close to a mismatch: normalization must not move the mismatch.
for pos in [19,20,21,29,30,31]:
 for op in ['I','D']:
  ref='ACGTGCTAGCATCGATCGTA'+'A'*12+'GCTAGCTACGTACGATCGTAGCATCGATCGATCGTAGCATCGTACGTAGC'
  a=list(ref);a[pos]='C' if a[pos]!='C' else 'G';a=''.join(a);a=a[:26]+('A'+a[26:] if op=='I' else a[27:]);profiles.append((f'repeat-{pos}-{op}',ref,a))
payload=lambda rf,c:f'chr1\t101\t{rf}\t{c}\n'
original=run(java,''.join(payload(r,c) for _,r,c in profiles)).splitlines();assert len(original)==len(profiles)
results=[];admitted=0
for (name,ref,c),expected in zip(profiles,original):
 p=proc([events,'--mixed-events'],payload(ref,c))
 if p.returncode==0:
  assert p.stdout.strip()==expected,(name,p.stdout,expected,ref,c);admitted+=1
 else:
  assert p.returncode==2 and not p.stdout
  late=proc([events,'--mixed-events'],payload(ref,ref)+payload(ref,c));assert late.returncode==2 and not late.stdout
 results.append({'case':name,'reference':ref,'candidate':c,'original_events':expected,'exit':p.returncode,'error':p.stderr.strip()})
assert admitted>80
# True cross-haplotype spanning-deletion/SNP overlap, not just overlapping fixture edits.
ref=''.join(rng.choice('ACGT') for _ in range(81));deletion=ref[:35]+ref[38:];snp=ref[:36]+('A' if ref[36]!='A' else 'C')+ref[37:]
def mp(h):return '\t'.join(['chr1','101','15',ref,','.join(h),';'.join('-1,-8' if i%2 else '-8,-1' for i in range(len(h)))])+'\n'
guards=[]
for name,haps in [('spanning_deletion_snp',[ref,deletion,snp]),('duplicate_haplotype',[ref,snp,snp]),('multiallelic_site',[ref,snp,ref[:36]+next(b for b in 'ACGT' if b not in (ref[36],snp[36]))+ref[37:]])]:
 p=proc([mapping,'--mixed-events'],mp(haps));assert p.returncode==2 and not p.stdout,(name,p)
 good=mp([ref,snp]);q=proc([mapping,'--mixed-events'],good+mp(haps));assert q.returncode==2 and not q.stdout
 evidence=run(java,''.join(payload(ref,c) for c in haps)).splitlines()
 if name=='spanning_deletion_snp':
  assert 'overlapping or spanning-deletion' in p.stderr
  es=[e.split(',') for line in evidence if line!='.' for e in line.split(';')];es.sort(key=lambda e:int(e[1]));assert any(int(a[2])>=int(b[1]) for a,b in zip(es,es[1:])),evidence
 guards.append({'case':name,'reference':ref,'haplotypes':haps,'original_events':evidence,'error':p.stderr.strip(),'late_failure_stdout_empty':True})
boundary=[]
for name,rf,c,start in [('leading_insertion','ACGTTGCACTGATCGATGCTACGA','TACGTTGCACTGATCGATGCTACGA',101),('leading_deletion','ACGTTGCACTGATCGATGCTACGA','CGTTGCACTGATCGATGCTACGA',101),('terminal_insertion','ACGTTGCACTGATCGATGCTACGA','ACGTTGCACTGATCGATGCTACGAT',101),('coordinate_overflow','ACGT','AGGT',2147483647)]:
 p=proc([events,'--mixed-events'],f'chr1\t{start}\t{rf}\t{c}\n');assert p.returncode==2 and not p.stdout
 boundary.append({'case':name,'error':p.stderr.strip(),'stdout_empty':True})
out={'boundary_guards':boundary,'stage':89,'event_profiles':len(profiles),'matched_admitted':admitted,'rejected':len(profiles)-admitted,'profiles':results,'mapping_guards':guards,'scope':'component-only normalization and mapping guards, no original full caller equivalence'}
(R/'docs/mixed-event-guard-results.json').write_text(json.dumps(out,indent=2)+'\n');print({k:v for k,v in out.items() if k not in ['profiles','mapping_guards']})
