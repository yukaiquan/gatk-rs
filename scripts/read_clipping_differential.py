#!/usr/bin/env python3
"""Terminal soft clipping -> quality capping -> EXACT PairHMM, direct original JAR."""
import hashlib,json,math,pathlib,random,re,subprocess
root=pathlib.Path(__file__).resolve().parents[1];w=root/'tests/work/read-clipping';w.mkdir(parents=True,exist_ok=True)
jar=root/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar';jh=hashlib.file_digest(jar.open('rb'),'sha256').hexdigest();assert jh==json.loads((root/'docs/upstream-lock.json').read_text())['local_jar_sha256']
subprocess.run(['java','-XX:-UsePerfData','-m','jdk.compiler/com.sun.tools.javac.Main','-proc:none','-cp',str(jar),'-d',str(w),str(root/'tests/oracles/CallerQualityProbe.java'),str(root/'tests/oracles/ReadClippingProbe.java')],check=True)
java=['java','-XX:-UsePerfData','-Xmx512m','-cp',str(w)+':'+str(jar),'org.broadinstitute.hellbender.utils.pairhmm.ReadClippingProbe']
b=subprocess.run([str(root/'scripts/cargo-local'),'build','--release','--locked','--example','read_clipping','--message-format=json'],capture_output=True,text=True,check=True);binary=next(json.loads(x)['executable'] for x in b.stdout.splitlines() if json.loads(x).get('executable'))
rng=random.Random(470062)
def row(cigar,start=10,bases=None,bq=None,mq=60):
 n=sum(int(k) for k,op in re.findall(r'(\d+)([A-Z=])',cigar) if op in 'MIS=X')
 if bases is None:bases=''.join(rng.choices('ACGTN',k=n))
 if bq is None:bq=[rng.randrange(61) for _ in bases]
 iq=[rng.randrange(61) for _ in bases];dq=[rng.randrange(61) for _ in bases]
 return '\t'.join([cigar,str(start),bases,*[','.join(map(str,q)) for q in [bq,iq,dq]],str(mq),'TT'+bases+'GG'])
groups={'terminal_combinations':[],'internal_cigars':[],'seeded':[]}
for left in range(8):
 for right in range(8):
  for lh,rh in [(0,0),(3,0),(0,5),(3,5)]:
   cigar=(f'{lh}H' if lh else '')+(f'{left}S' if left else '')+'12M'+(f'{right}S' if right else '')+(f'{rh}H' if rh else '')
   groups['terminal_combinations'].append(row(cigar,mq=rng.choice([0,5,18,60,127,255])))
for core in ['4M2I5M','4M2D5M','4M20N5M','3=2X4=','3M2I4M2D5M','1M','4092M','3M1I2=1D4X']:
 for l,r in [(0,0),(2,0),(0,2),(2,2)]:groups['internal_cigars'].append(row((f'{l}S' if l else '')+core+(f'{r}S' if r else '')))
# For longest inputs keep the candidate within the likelihood sequence limit.
groups['internal_cigars']=[x.rsplit('\t',1)[0]+'\t'+x.split('\t')[2] if len(x.split('\t')[7])>4096 else x for x in groups['internal_cigars']]
# Avoid exceeding PairHMM cell budget in the long-read clipping boundary case.
groups['internal_cigars']=[x.rsplit('\t',1)[0]+'\t'+'ACGT' if len(x.split('\t')[2])>2000 else x for x in groups['internal_cigars']]
for _ in range(300):
 core=f'{rng.randint(1,20)}M'
 for j in range(rng.randrange(5)):core+=f'{rng.randint(1,5)}{rng.choice("IDN")}'+f'{rng.randint(1,20)}{rng.choice(["M","=","X"])}'
 l=rng.randint(1,10);r=rng.randint(1,10);groups['seeded'].append(row(f'{rng.randint(1,5)}H{l}S'+core+f'{r}S{rng.randint(1,5)}H',start=rng.randint(1,100000)))
meta=json.loads((root/'docs/pileup-real-source.json').read_text());source=root/meta['local_path'];assert hashlib.file_digest(source.open('rb'),'sha256').hexdigest()==meta['sha256']
extract='import pysam,json,sys\nassert pysam.__version__=="0.23.3"\nwith pysam.AlignmentFile(sys.argv[1],"rb") as f: print(json.dumps([(r.cigarstring,r.reference_start+1,r.query_sequence,list(r.query_qualities),r.mapping_quality) for r in f if not r.is_unmapped and r.query_sequence and r.query_qualities is not None]))'
real=json.loads(subprocess.check_output([str(root/'upstream/csi-oracle-venv/bin/python'),'-c',extract,str(source)]));groups['real_reads']=[];groups['real_reads_added_soft_flanks']=[]
for cigar,start,bases,q,mq in real:
 groups['real_reads'].append(row(cigar,start,bases,q,mq))
 # Derived synthetic flanks; original central sequence, quality and mapping position retained.
 ops=[[int(n),op] for n,op in re.findall(r'(\d+)([A-Z=])',cigar)]
 left=1 if ops[0][1]=='H' else 0
 if ops[left][1]=='S':ops[left][0]+=2
 else:ops.insert(left,[2,'S'])
 right=len(ops)-1 if ops[-1][1]=='H' else len(ops)
 if ops[right-1][1]=='S':ops[right-1][0]+=3
 else:ops.insert(right,[3,'S'])
 derived=''.join(str(n)+op for n,op in ops)
 groups['real_reads_added_soft_flanks'].append(row(derived,start,'AC'+bases+'TGA',[10,11]+q+[12,13,14],mq))
report=[]
for name,rows in groups.items():
 payload='\n'.join(rows)+'\n';a=subprocess.run(java,input=payload,text=True,capture_output=True,timeout=180);assert a.returncode==0,a.stderr
 b=subprocess.run([binary],input=payload,text=True,capture_output=True,timeout=180);assert b.returncode==0,b.stderr
 aa=a.stdout.splitlines();bb=b.stdout.splitlines();assert len(aa)==len(bb)==len(rows)
 exact=True;errors=[]
 for x,y in zip(aa,bb):
  x=x.split('\t');y=y.split('\t');exact &= x[:-1]==y[:-1];v=float(x[-1]);u=float(y[-1]);errors.append(0 if u==v else abs(u-v))
 good=exact and all(not math.isnan(e) and e<=1e-10 for e in errors);report.append(dict(group=name,reads=len(rows),both_strands_checked_in_oracle=True,fields_exact=exact,max_absolute_log10_error=max(errors),input_sha256=hashlib.sha256(payload.encode()).hexdigest(),**{'pass':good}));print(name,good,max(errors),flush=True)
 if not exact:
  for x,y in zip(aa,bb):
   if x.split('\t')[:-1]!=y.split('\t')[:-1]: print('mismatch',x,y);break
safety=[];goodrow=row('8M');bad_cigars=['*','0M','08M','8','8Q','8S','2S2D6M','6M2I','4M1I1D3M','2M2S4M','4M4M','2147483647H1S7M','8H','42949672960M','4M1P4M','8M1H1S']
for cigar in bad_cigars:
 f=goodrow.split('\t');f[0]=cigar;p=subprocess.run([binary],input=goodrow+'\n'+'\t'.join(f)+'\n',text=True,capture_output=True);safety.append(dict(case='cigar_'+cigar,exit=p.returncode,**{'pass':p.returncode==2 and not p.stdout}))
for name,index,value in [('zero_start',1,'0'),('overflow_start',1,'2147483647'),('alphabet',2,'RRRRRRRR'),('missing_quality',3,','.join(['255']*8)),('short_quality',4,'30'),('bad_mapq',6,'256')]:
 f=goodrow.split('\t');f[index]=value;p=subprocess.run([binary],input=goodrow+'\n'+'\t'.join(f)+'\n',text=True,capture_output=True);safety.append(dict(case=name,exit=p.returncode,**{'pass':p.returncode==2 and not p.stdout}))
for name,payload in [('input_budget','x'*(8*1024*1024+1)),('pair_budget',(goodrow+'\n')*10001),('read_budget',row('4097M')),('cigar_budget','1H'*4097+'\t'+goodrow.split('\t',1)[1]),('element_budget',row('1M1I'*512+'1M')),('aggregate_cells',(row('2000M').rsplit('\t',1)[0]+'\t'+'A'*2000+'\n')*6)]:
 p=subprocess.run([binary],input=payload+'\n',text=True,capture_output=True,timeout=90);safety.append(dict(case=name,exit=p.returncode,**{'pass':p.returncode==2 and not p.stdout}))
(root/'docs/read-clipping-results.json').write_text(json.dumps(dict(baseline='GATK 4.7.0.0 hardClipSoftClippedBases -> capMinimumReadQualities -> Log10PairHMM(true)',jar_sha256=jh,real_source_sha256=meta['sha256'],real_scope='Original mapped read sequence/base-quality/CIGAR/position/MAPQ; synthetic IQ/DQ and haplotypes; separate explicitly synthetic soft-flank derivations',cases=report,safety=safety),indent=2,allow_nan=False)+'\n');assert all(x['pass'] for x in report+safety)
