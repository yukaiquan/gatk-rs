#!/usr/bin/env python3
"""Pinned original Java aligner and caller CIGAR; deterministic synthetic inputs only."""
import hashlib,itertools,json,pathlib,random,subprocess
R=pathlib.Path(__file__).resolve().parents[1];W=R/'tests/work/haplotype-alignment';W.mkdir(parents=True,exist_ok=True)
J=R/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar'
assert hashlib.sha256(J.read_bytes()).hexdigest()==json.loads((R/'docs/upstream-lock.json').read_text())['local_jar_sha256']
def proc(cmd,data=None):return subprocess.run(list(map(str,cmd)),cwd=R,input=data,text=True,capture_output=True,timeout=240)
def run(cmd,data=None):
 p=proc(cmd,data)
 if p.returncode:raise RuntimeError(f'{cmd}: {p.stderr[-3000:]}')
 return p.stdout
run(['java','-XX:-UsePerfData','-m','jdk.compiler/com.sun.tools.javac.Main','-proc:none','-cp',J,'-d',W,R/'tests/oracles/HaplotypeAlignmentProbe.java',R/'tests/oracles/AssemblyPathsProbe.java'])
b=run([R/'scripts/cargo-local','build','--release','--locked','--examples','--message-format=json']);bins={x['target']['name']:x['executable'] for x in map(json.loads,b.splitlines()) if x.get('executable')};binary=bins['haplotype_alignment']
oracle=['java','-XX:-UsePerfData','-Xmx512m','-cp',f'{W}:{J}','org.broadinstitute.hellbender.utils.smithwaterman.HaplotypeAlignmentProbe']
rng=random.Random(470072)
words=[''.join(x) for n in range(1,5) for x in itertools.product('AC',repeat=n)]
raw=[f'{mode}\t{r}\t{a}' for mode in ['softclip','indel'] for r in words for a in words]
for _ in range(500):
 r=''.join(rng.choices('ACGTN',k=rng.randrange(1,100)));a=''.join(rng.choices('ACGTN',k=rng.randrange(1,100)))
 for mode in ['softclip','indel']:raw.append(f'{mode}\t{r}\t{a}')
raw.extend([f'{mode}\t{r}\t{a}' for mode in ['softclip','indel'] for r,a in [('ACAC','AC'),('A'*1000,'A'*1000),('A','C'*1024),('ACGT','TACGTA')]])
for start in range(0,len(raw),100):
 data='\n'.join(raw[start:start+100])+'\n';actual=run([binary],data).splitlines();expected=run(oracle,data).splitlines()
 assert len(actual)==len(expected)
 for row,a,b in zip(raw[start:start+100],actual,expected):assert a==b,(row,a,b)
# Controlled caller cases: identical, substitutions, and single pure insertion/deletion.
cases=[]
def add(r,a,kind):cases.append((f'caller\t{r}\t{a}',kind))
for r in ['A','ACGT','CAAAAAG','ACACACAC','G'*40]+[''.join(rng.choices('ACGT',k=n)) for n in [10,25,60,100,200,480]]:
 add(r,r,'identical')
 for pos in range(len(r)):
  if len(r)>60 and pos not in [0,1,len(r)//2,len(r)-2,len(r)-1]:continue
  add(r,r[:pos]+next(b for b in 'ACGT' if b!=r[pos])+r[pos+1:],'snp')
 for pos in sorted(set([0,1,len(r)//2,len(r)-1,len(r)])):
  for length in [1,2,3,8,32]:
   ins=''.join(rng.choices('ACGT',k=length))
   if len(r)+length<=512:add(r,r[:pos]+ins+r[pos:],'insertion')
   if pos+length<=len(r) and len(r)>length:add(r,r[:pos]+r[pos+length:],'deletion')
for r in words:
 for a in words:add(r,a,'exhaustive_short')
expected=[]
for start in range(0,len(cases),150):expected.extend(run(oracle,'\n'.join(x[0] for x in cases[start:start+150])+'\n').splitlines())
assert len(expected)==len(cases)
accepted={};rejected={};reasons={}
for (row,kind),want in zip(cases,expected):
 p=proc([binary],row+'\n')
 if p.returncode:
  assert p.returncode==2 and not p.stdout,(row,p)
  rejected[kind]=rejected.get(kind,0)+1;reason=p.stderr.strip();reasons[reason]=reasons.get(reason,0)+1
 else:
  assert p.stdout.strip()==want,(row,p.stdout,want)
  accepted[kind]=accepted.get(kind,0)+1
# Unsupported/invalid input must not emit a previous successful row.
bad=['caller\t\tA','caller\tN\tA','caller\ta\tA','caller\t'+'A'*513+'\tA','indel\t'+'A'*1024+'\t'+'A'*1024,'wrong\tA\tA','caller\tACGT\tAGTTAC','softclip\tAX\tAA','caller\tCAG\tC'+'A'*34+'G']
for row in bad:
 p=proc([binary],'caller\tA\tA\n'+row+'\n');assert p.returncode==2 and not p.stdout,(row,p)
# Independently compose original graph extraction and original caller CIGAR.
ref='AACGTTGCACTGATCGATGCTACGA'
variants=[ref[:11]+'A'+ref[12:],ref[:11]+'AA'+ref[11:],ref[:11]+ref[12:]]
graph_oracle=oracle[:-1]+['org.broadinstitute.hellbender.tools.walkers.haplotypecaller.readthreading.AssemblyPathsProbe']
flows=0;aligned_paths=0
for alt in variants:
 for copies in [1,3]:
  for threshold in [0,2,4]:
   head=f'7\t{ref}\t'+','.join([alt]*copies)+f'\t{threshold}\n'
   original=run(graph_oracle,head).strip().split('\t')[2]
   candidates=[x.rsplit(',',1)[0] for x in original.split(';')]
   expected_alignments=run(oracle,'\n'.join(f'caller\t{ref}\t{s}' for s in candidates)+'\n').splitlines()
   expected_map=dict(zip(candidates,expected_alignments))
   actual=run([bins['aligned_candidates']],head).splitlines()
   actual_map={line.split('\t',1)[0]:line.split('\t',1)[1] for line in actual}
   assert actual_map==expected_map,(head,actual_map,expected_map)
   # Preserve actual native candidate order rather than silently reranking.
   native_paths=run([bins['assembly_paths']],head).strip().split('\t')[2]
   assert [line.split('\t',1)[0] for line in actual]==[x.rsplit(',',1)[0] for x in native_paths.split(';')]
   flows+=1;aligned_paths+=len(actual)
for head in [f'7\t{ref}\t{ref[:11]+"CC"+ref[12:]}\t0\n', '7\t'+'A'*520+'\t.\t0\n',f'7\t{ref}\t.\t0\nextra\n']:
 p=proc([bins['aligned_candidates']],head);assert p.returncode==2 and not p.stdout,(head,p)
summary={'baseline':'GATK 4.7.0.0 Java aligner NEW_SW_PARAMETERS; CigarUtils.calculateCigar SOFTCLIP','data':'deterministic synthetic only; seed 470072','raw_exact_pairs':len(raw),'caller_tested':len(cases),'caller_accepted_exact_by_class':accepted,'caller_explicitly_rejected_by_class':rejected,'rejection_reasons':reasons,'invalid_batch_stdout_protection':len(bad),'original_graph_alignment_flows':flows,'aligned_candidate_paths':aligned_paths,'integrated_invalid_stdout_protection':3,'native_simd_parity':'not tested','full_HaplotypeCaller':'not implemented'}
(R/'docs/haplotype-alignment-differential-results.json').write_text(json.dumps(summary,indent=2)+'\n');print(json.dumps(summary,indent=2))
