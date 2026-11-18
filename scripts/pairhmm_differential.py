#!/usr/bin/env python3
"""Direct differential against pinned exact-log PairHMM, not full HaplotypeCaller."""
import hashlib,json,math,pathlib,random,subprocess
root=pathlib.Path(__file__).resolve().parents[1];work=root/'tests/work/pairhmm';work.mkdir(parents=True,exist_ok=True)
jar=root/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar'
jar_hash=hashlib.file_digest(jar.open('rb'),'sha256').hexdigest();assert jar_hash==json.loads((root/'docs/upstream-lock.json').read_text())['local_jar_sha256']
subprocess.run(['java','-XX:-UsePerfData','-m','jdk.compiler/com.sun.tools.javac.Main','-proc:none','-cp',str(jar),'-d',str(work),str(root/'tests/oracles/PairHMMProbe.java')],check=True)
java=['java','-XX:-UsePerfData','-Xmx512m','-cp',str(work)+':'+str(jar),'org.broadinstitute.hellbender.utils.pairhmm.PairHMMProbe']
b=subprocess.run([str(root/'scripts/cargo-local'),'build','--release','--locked','--example','pairhmm','--message-format=json'],capture_output=True,text=True,check=True)
binary=next(json.loads(x)['executable'] for x in b.stdout.splitlines() if json.loads(x).get('executable'))
def line(h,r,bq=30,iq=40,dq=40,gcp=10):
 def field(q): return ','.join(map(str,[q]*len(r) if isinstance(q,int) else q))
 return '\t'.join([h,r,*map(field,[bq,iq,dq,gcp])])
groups={};rng=random.Random(4700)
# Exhaust all legal gap-open pairs; length two exposes match-to-match transitions.
groups['all_gap_open_pairs']=[line('AC','AC',30,i,d,10) for i in range(128) for d in range(128)]
groups['base_quality_range']=[line(h,r,q,40,40,10) for q in range(255) for h,r in [('A','A'),('A','C'),('N','A'),('A','N')]]
groups['gap_continuation_range']=[line('ACGTAC','ACTAC',30,40,35,q) for q in range(128)]
groups['seeded_variable_qualities']=[]
for _ in range(250):
 n=rng.randint(1,100);m=rng.randint(1,150);h=''.join(rng.choices('ACGTN',k=m));r=''.join(rng.choices('ACGTN',k=n))
 groups['seeded_variable_qualities'].append(line(h,r,[rng.randrange(255) for _ in r],*[ [rng.randrange(128) for _ in r] for _ in range(3)]))
groups['indels_flanks_and_extremes']=[line(h,r,q,iq,dq,g) for h,r,q,iq,dq,g in [
 ('ACGT','ACGGT',30,40,40,10),('ACGGT','ACGT',30,40,40,10),('TTACGTGG','ACGT',30,40,40,10),
 ('A','A'*100,30,40,40,10),('A'*100,'A',30,40,40,10),('N'*50,'A'*40,0,40,40,10),
 ('A'*1000,'C'*1000,254,127,127,127),('A'*4096,'A',254,127,127,127),('A','A'*4096,30,40,40,10),
 ('AC'*1000,'AC'*1000,30,40,40,10)]]
meta=json.loads((root/'docs/pileup-real-source.json').read_text());source=root/meta['local_path'];assert hashlib.file_digest(source.open('rb'),'sha256').hexdigest()==meta['sha256']
# Real sequences/qualities are used unchanged. Candidate haplotypes here are synthetic,
# explicitly not assembled haplotypes or known truth alleles.
extract='''import pysam,json,sys
assert pysam.__version__=="0.23.3"
with pysam.AlignmentFile(sys.argv[1],"rb") as f:
 print(json.dumps([(r.query_sequence,list(r.query_qualities)) for r in f if r.query_sequence and r.query_qualities is not None]))
'''
real=json.loads(subprocess.check_output([str(root/'upstream/csi-oracle-venv/bin/python'),'-c',extract,str(source)]));groups['real_read_synthetic_candidates']=[]
for r,q in real:
 if not set(r)<=set('ACGTN'):continue
 mid=len(r)//2;sub='C' if r[mid]!='C' else 'A'
 for h in [r,'TT'+r+'GG',r[:mid]+sub+r[mid+1:],r[:mid]+'A'+r[mid:],r[:mid]+r[mid+1:]]:
  if h:groups['real_read_synthetic_candidates'].append(line(h,r,q))
report=[]
for name,rows in groups.items():
 observed=[];expected=[]
 # Limit each probe invocation's aggregate work to its explicit budget.
 batches=[];batch=[];cells=0
 for row in rows:
  f=row.split('\t');cost=len(f[0])*len(f[1])
  if batch and (len(batch)>=5000 or cells+cost>10_000_000):batches.append(batch);batch=[];cells=0
  batch.append(row);cells+=cost
 if batch:batches.append(batch)
 for batch in batches:
  payload='\n'.join(batch)+'\n'
  a=subprocess.run(java,input=payload,text=True,capture_output=True,timeout=180);assert a.returncode==0,a.stderr
  b=subprocess.run([binary],input=payload,text=True,capture_output=True,timeout=180);assert b.returncode==0,b.stderr
  assert len(a.stdout.splitlines())==len(batch)==len(b.stdout.splitlines())
  expected.extend(map(float,a.stdout.splitlines()));observed.extend(map(float,b.stdout.splitlines()))
 errors=[0.0 if a==b else abs(a-b) for a,b in zip(expected,observed)];maximum=max(errors,default=0.0)
 good=all(not math.isnan(e) and e<=1e-10 for e in errors)
 report.append(dict(group=name,pairs=len(rows),max_absolute_log10_error=maximum,zero_probability_pairs=sum(x==-math.inf for x in observed),input_sha256=hashlib.sha256(('\n'.join(rows)+'\n').encode()).hexdigest(),**{'pass':good}))
 print(name,len(rows),maximum,good,flush=True)
 if not good:
  for i,e in enumerate(errors):
   if not e<=1e-10:print('mismatch',i,expected[i],observed[i]);break
# Reject unsupported values instead of silently normalizing them; original observations retained.
invalid=[('short_quality',line('AC','AC',[30])),('base_255',line('A','A',255)),('insertion_128',line('A','A',30,128)),('deletion_128',line('A','A',30,40,128)),('continuation_128',line('A','A',30,40,40,128)),('lowercase',line('a','A')),('ambiguity',line('R','A')),('empty_haplotype',line('','A')),('oversize',line('A'*4097,'A')),('cell_budget',line('A'*2001,'A'*2000))]
safety=[]
for name,row in invalid:
 b=subprocess.run([binary],input=line('A','A')+'\n'+row+'\n',text=True,capture_output=True,timeout=60)
 # Resource-budget failures are project limits, not upstream malformed-input behavior.
 oracle=None
 if name not in ['oversize','cell_budget']:
  a=subprocess.run(java,input=row+'\n',text=True,capture_output=True,timeout=60);assert a.returncode==0,a.stderr;oracle=a.stdout.strip()
 expected_oracle={'short_quality':'ERROR:IllegalArgumentException','base_255':'ERROR:ArrayIndexOutOfBoundsException','insertion_128':'ERROR:IllegalArgumentException','deletion_128':'ERROR:IllegalArgumentException','continuation_128':'ERROR:IllegalArgumentException','empty_haplotype':'ERROR:IllegalArgumentException','lowercase':'-3.522878745280338','ambiguity':'-3.522878745280338'}.get(name)
 assert oracle==expected_oracle,(name,oracle)
 safety.append(dict(case=name,rust_exit=b.returncode,empty_stdout=not b.stdout,oracle=oracle,**{'pass':b.returncode==2 and not b.stdout}))
# Developer-probe framing/resource failures also publish no partial results.
for name,payload in [('columns','A\tA\n'),('noninteger',line('A','A').replace('30','bad')),('negative',line('A','A',-1)),('oversized_byte',line('A','A',256)),('input_budget','x'*(8*1024*1024+1)),('pair_budget',(line('A','A')+'\n')*10001),('aggregate_cells',(line('A'*2000,'A'*2000)+'\n')*6)]:
 b=subprocess.run([binary],input=payload,text=True,capture_output=True,timeout=90)
 safety.append(dict(case=name,rust_exit=b.returncode,empty_stdout=not b.stdout,oracle=None,**{'pass':b.returncode==2 and not b.stdout}))
result=dict(baseline='GATK 4.7.0.0 Log10PairHMM(true), raw adjusted inputs; not HaplotypeCaller',jar_sha256=jar_hash,tolerance_absolute_log10=1e-10,real_source_sha256=meta['sha256'],real_derivation='Unchanged BAM sequences/base qualities; synthetic haplotype candidates, uniform IQ/DQ 40 and GCP 10; no assembly or truth calls',cases=report,safety=safety)
(root/'docs/pairhmm-results.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')
assert all(x['pass'] for x in report+safety),result
