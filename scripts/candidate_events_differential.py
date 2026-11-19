#!/usr/bin/env python3
"""Original CigarUtils -> EventMap, zero MNP distance; synthetic strings only."""
import hashlib,itertools,json,pathlib,random,subprocess
R=pathlib.Path(__file__).resolve().parents[1];W=R/'tests/work/candidate-events';W.mkdir(parents=True,exist_ok=True)
J=R/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar'
assert hashlib.sha256(J.read_bytes()).hexdigest()==json.loads((R/'docs/upstream-lock.json').read_text())['local_jar_sha256']
def proc(cmd,data=None):return subprocess.run(list(map(str,cmd)),cwd=R,input=data,text=True,capture_output=True,timeout=240)
def run(cmd,data=None):
 p=proc(cmd,data)
 if p.returncode:raise RuntimeError(f'{cmd}: {p.stderr[-3000:]}')
 return p.stdout
run(['java','-XX:-UsePerfData','-m','jdk.compiler/com.sun.tools.javac.Main','-proc:none','-cp',J,'-d',W,R/'tests/oracles/CandidateEventsProbe.java',R/'tests/oracles/AssemblyPathsProbe.java'])
b=run([R/'scripts/cargo-local','build','--release','--locked','--examples','--message-format=json']);bins={x['target']['name']:x['executable'] for x in map(json.loads,b.splitlines()) if x.get('executable')};binary=bins['haplotype_events']
oracle=['java','-XX:-UsePerfData','-Xmx512m','-cp',f'{W}:{J}','org.broadinstitute.hellbender.utils.haplotype.CandidateEventsProbe']
rng=random.Random(470073);cases=[]
def add(r,a,kind,start=101):cases.append((f'synthetic_1\t{start}\t{r}\t{a}',kind))
for r in ['A','ACGT','CAAAAAG','ACACACAC','G'*40]+[''.join(rng.choices('ACGT',k=n)) for n in [10,25,60,100,200,480]]:
 for start in [1,101,2147483647-len(r)+1]:
  add(r,r,'identical',start)
  for pos in sorted(set([0,len(r)//2,len(r)-1])):
   add(r,r[:pos]+next(b for b in 'ACGT' if b!=r[pos])+r[pos+1:],'snp',start)
  for pos in sorted(set([0,1,len(r)//2,len(r)-1,len(r)])):
   for length in [1,2,3,8,32]:
    if len(r)+length<=512:add(r,r[:pos]+''.join(rng.choices('ACGT',k=length))+r[pos:],'insertion',start)
    if pos+length<=len(r) and len(r)>length:add(r,r[:pos]+r[pos+length:],'deletion',start)
for r,a in [('ACGT','AGAT'),('ACGTACGT','AGGTTCGA'),('ACGT','TCGA')]:
 for start in [1,1001]:add(r,a,'multiple_snps',start)
words=[''.join(x) for n in range(1,5) for x in itertools.product('AC',repeat=n)]
for r in words:
 for a in words:add(r,a,'exhaustive_short')
expected=[]
for offset in range(0,len(cases),200):expected.extend(run(oracle,'\n'.join(x[0] for x in cases[offset:offset+200])+'\n').splitlines())
assert len(expected)==len(cases)
accepted={};rejected={};reasons={};event_count=0;boundary=0
for (row,kind),want in zip(cases,expected):
 p=proc([binary],row+'\n')
 if p.returncode:
  assert p.returncode==2 and not p.stdout,(row,p)
  reason=p.stderr.strip();rejected[kind]=rejected.get(kind,0)+1;reasons[reason]=reasons.get(reason,0)+1
  if 'boundary' in reason:assert want=='.',(row,want);boundary+=1
 else:
  assert p.stdout.strip()==want,(row,p.stdout,want)
  accepted[kind]=accepted.get(kind,0)+1;event_count+=0 if want=='.' else len(want.split(';'))
  contig,start,reference,candidate=row.split('\t');start=int(start);rebuilt=reference
  for raw_event in reversed([] if want=='.' else want.split(';')):
   c,lo,hi,rf,alt=raw_event.split(',');lo=int(lo);hi=int(hi)
   assert c==contig and start<=lo<=hi<start+len(reference)
   assert hi-lo+1==len(rf) and reference[lo-start:hi-start+1]==rf
   rebuilt=rebuilt[:lo-start]+alt+rebuilt[hi-start+1:]
  assert rebuilt==candidate,(row,want,rebuilt)
# Explicit boundary contract: reject original-suppressed events, including interior reference slices.
for start in [1,1001]:
 for r,a in [('ACGT','TACGT'),('ACGT','ACGTA'),('ACGT','CGT'),('AAAA','AAA')]:
  row=f'syn\t{start}\t{r}\t{a}\n';assert run(oracle,row).strip()=='.'
  p=proc([binary],row);assert p.returncode==2 and not p.stdout and 'boundary' in p.stderr
# Compose original graph extraction -> original CIGAR -> original EventMap.
ref='AACGTTGCACTGATCGATGCTACGA';heads=[]
for alt in [ref[:11]+'A'+ref[12:],ref[:11]+'AA'+ref[11:],ref[:11]+ref[12:]]:
 for copies in [1,3]:
  for threshold in [0,2,4]:heads.append(f'7\t{ref}\t'+','.join([alt]*copies)+f'\t{threshold}')
graph_oracle=oracle[:-1]+['org.broadinstitute.hellbender.tools.walkers.haplotypecaller.readthreading.AssemblyPathsProbe']
graphs=run(graph_oracle,'\n'.join(heads)+'\n').splitlines();paths=[];event_rows=[]
for graph in graphs:
 candidates=[x.rsplit(',',1)[0] for x in graph.split('\t')[2].split(';')];paths.append(candidates)
 event_rows.extend(f'syn\t1001\t{ref}\t{s}' for s in candidates)
event_lines=iter(run(oracle,'\n'.join(event_rows)+'\n').splitlines());flow_events=0
for head,candidates in zip(heads,paths):
 expected_map={c:next(event_lines) for c in candidates}
 result=run([binary,'--assembly'],'syn\t1001\t'+head+'\n').splitlines();actual_map=dict(line.split('\t',1) for line in result)
 assert actual_map==expected_map,(head,actual_map,expected_map)
 native=run([bins['assembly_paths']],head+'\n').strip().split('\t')[2]
 assert [line.split('\t')[0] for line in result]==[x.rsplit(',',1)[0] for x in native.split(';')]
 flow_events+=sum(0 if e=='.' else len(e.split(';')) for e in actual_map.values())
# Each malformed or unresolved row also follows a valid row: no partial stdout.
bad=['syn\t0\tA\tC','syn\t2147483648\tA\tC','syn\t2147483647\tAA\tAA','syn\t-1\tA\tC','\t1\tA\tC','bad,name\t1\tA\tC','syn\t1\tN\tA','syn\t1\t\tA','syn\t1\tACGT\tAGTTAC','syn\t1\tACGT\tACGTA','syn\t1\tACGT\tCGT','syn\t1\t'+'A'*513+'\tA','syn\t1\tCAG\tC'+'A'*34+'G']
for row in bad:
 p=proc([binary],'syn\t1\tA\tC\n'+row+'\n');assert p.returncode==2 and not p.stdout,(row,p)
for head in [f'syn\t1001\t7\t{ref}\t{ref[:11]+"CC"+ref[12:]}\t0\n',f'syn\t2147483647\t7\t{ref}\t.\t0\n',f'syn\t1\t7\t{ref}\t.\t0\nextra\n']:
 p=proc([binary,'--assembly'],head);assert p.returncode==2 and not p.stdout,(head,p)
resource_inputs=[('syn\t1\tA\tC\n'*10001,'profile budget'),(('syn\t1\t'+'A'*512+'\t'+'A'*512+'\n')*71,'batch work budget'),('x'*(1024*1024+1),'input budget'),('x'*256+'\t1\tA\tC\n','contig requires')]
for data,reason in resource_inputs:
 p=proc([binary],data);assert p.returncode==2 and not p.stdout and reason in p.stderr,(reason,p)
summary={'stage':73,'baseline':'GATK 4.7.0.0 CigarUtils + EventMap, maxMnpDistance=0','data':'deterministic synthetic strings, seed 470073','profiles':len(cases),'accepted_exact_by_class':accepted,'rejected_by_class':rejected,'rejection_reasons':reasons,'accepted_events':event_count,'all_accepted_events_reconstruct_candidate':True,'resource_output_protection':len(resource_inputs),'boundary_rejections_confirmed_original_empty':boundary,'explicit_boundary_cases':8,'original_graph_event_flows':len(heads),'graph_candidate_paths':sum(map(len,paths)),'graph_events':flow_events,'invalid_batch_output_protection':len(bad),'invalid_assembly_output_protection':3,'scope':'candidate events only; no genotypes or complete calling; boundary rejection intentionally stricter than original omission'}
(R/'docs/candidate-events-results.json').write_text(json.dumps(summary,indent=2)+'\n');print(json.dumps(summary,indent=2))
