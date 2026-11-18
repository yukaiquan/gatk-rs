#!/usr/bin/env python3
"""Original private GATK capping stage + EXACT PairHMM, not complete read preparation."""
import hashlib,json,math,pathlib,random,subprocess
root=pathlib.Path(__file__).resolve().parents[1];w=root/'tests/work/caller-quality';w.mkdir(parents=True,exist_ok=True)
jar=root/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar';jh=hashlib.file_digest(jar.open('rb'),'sha256').hexdigest();assert jh==json.loads((root/'docs/upstream-lock.json').read_text())['local_jar_sha256']
subprocess.run(['java','-XX:-UsePerfData','-m','jdk.compiler/com.sun.tools.javac.Main','-proc:none','-cp',str(jar),'-d',str(w),str(root/'tests/oracles/CallerQualityProbe.java')],check=True)
java=['java','-XX:-UsePerfData','-Xmx512m','-cp',str(w)+':'+str(jar),'org.broadinstitute.hellbender.utils.pairhmm.CallerQualityProbe']
b=subprocess.run([str(root/'scripts/cargo-local'),'build','--release','--locked','--example','caller_quality','--message-format=json'],capture_output=True,text=True,check=True);binary=next(json.loads(x)['executable'] for x in b.stdout.splitlines() if json.loads(x).get('executable'))
def row(h='A',r='A',bq=30,iq=40,dq=40,mq=60,t=18,cap=True,gcp=10):
 def field(q):return ','.join(map(str,[q]*len(r) if isinstance(q,int) else q))
 return '\t'.join([h,r,field(bq),field(iq),field(dq),str(mq),str(t),str(cap).lower(),str(gcp)])
groups={'all_base_mapq_cap_combinations':[row(bq=q,mq=m,cap=c) for q in range(255) for m in range(256) for c in [True,False]],'all_threshold_base_combinations':[row(bq=q,t=t,cap=False) for q in range(255) for t in range(6,128)],'indel_byte_range':[row(iq=q,dq=254-q) for q in range(255)],'continuation_range':[row(h='ACGT',r='AGT',gcp=g) for g in range(128)]}
rng=random.Random(470061);groups['variable_positions']=[]
for _ in range(200):
 n=rng.randint(1,120);r=''.join(rng.choices('ACGTN',k=n));h='TT'+r+'GG';groups['variable_positions'].append(row(h,r,*[[rng.randrange(255) for _ in r] for _ in range(3)],mq=rng.randrange(256),t=rng.randrange(6,128),cap=rng.choice([True,False])))
meta=json.loads((root/'docs/pileup-real-source.json').read_text());source=root/meta['local_path'];assert hashlib.file_digest(source.open('rb'),'sha256').hexdigest()==meta['sha256']
extract='import pysam,json,sys\nassert pysam.__version__=="0.23.3"\nwith pysam.AlignmentFile(sys.argv[1],"rb") as f: print(json.dumps([(r.query_sequence,list(r.query_qualities),r.mapping_quality) for r in f if r.query_sequence and r.query_qualities is not None]))'
real=json.loads(subprocess.check_output([str(root/'upstream/csi-oracle-venv/bin/python'),'-c',extract,str(source)]));groups['real_reads']=[]
for r,q,m in real:
 for c in [True,False]:
  for h in [r,'TT'+r+'GG']:groups['real_reads'].append(row(h,r,q,mq=m,cap=c))
report=[]
for name,rows in groups.items():
 payload='\n'.join(rows)+'\n';a=subprocess.run(java,input=payload,text=True,capture_output=True,timeout=180);assert a.returncode==0,a.stderr
 expected=a.stdout.splitlines();observed=[]
 for start in range(0,len(rows),5000):
  b=subprocess.run([binary],input='\n'.join(rows[start:start+5000])+'\n',text=True,capture_output=True,timeout=90);assert b.returncode==0,b.stderr;observed.extend(b.stdout.splitlines())
 assert len(expected)==len(observed)==len(rows)
 errors=[];same=True
 for x,y in zip(expected,observed):
  x=x.split('\t');y=y.split('\t');same &= x[:4]==y[:4];v=float(x[4]);u=float(y[4]);errors.append(0.0 if v==u else abs(v-u))
 good=same and all(not math.isnan(e) and e<=1e-10 for e in errors);report.append(dict(group=name,pairs=len(rows),quality_arrays_exact=same,max_absolute_log10_error=max(errors),input_sha256=hashlib.sha256(payload.encode()).hexdigest(),**{'pass':good}));print(name,len(rows),max(errors),good,flush=True)
safety=[]
cases=[('missing_base',row(bq=255)),('missing_insertion',row(iq=255)),('missing_deletion',row(dq=255)),('threshold_low',row(t=5)),('threshold_high',row(t=128)),('gap_high',row(gcp=128)),('mapq_high',row(mq=256)),('short_quality',row(h='AA',r='AA',bq=[30])),('short_indel',row(h='AA',r='AA',iq=[30])),('empty_read',row(r='')),('invalid_base',row(r='R')),('length_limit',row(h='A',r='A'*4097)),('cell_limit',row(h='A'*2001,r='A'*2000)),('invalid_bool',row().replace('true','yes')),('columns','A\tA')]
for name,bad in cases:
 p=subprocess.run([binary],input=row()+'\n'+bad+'\n',text=True,capture_output=True,timeout=90);safety.append(dict(case=name,exit=p.returncode,no_partial_stdout=not p.stdout,**{'pass':p.returncode==2 and not p.stdout}))
for name,payload in [('input_limit','x'*(8*1024*1024+1)),('pair_limit',(row()+'\n')*10001),('aggregate_cells',(row(h='A'*2000,r='A'*2000)+'\n')*6)]:
 p=subprocess.run([binary],input=payload,text=True,capture_output=True,timeout=90);safety.append(dict(case=name,exit=p.returncode,no_partial_stdout=not p.stdout,**{'pass':p.returncode==2 and not p.stdout}))
(root/'docs/caller-quality-results.json').write_text(json.dumps(dict(baseline='GATK 4.7.0.0 private capMinimumReadQualities then Log10PairHMM(true)',jar_sha256=jh,real_source_sha256=meta['sha256'],real_scope='Unchanged BAM base qualities and MAPQ; synthetic IQ/DQ=40 and candidate haplotypes; no PCR/clipping or caller accuracy claim',cases=report,safety=safety),indent=2,allow_nan=False)+'\n');assert all(x['pass'] for x in report+safety)
