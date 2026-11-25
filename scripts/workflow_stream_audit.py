#!/usr/bin/env python3
"""Fresh pinned-original chain vs native streamed workflow; synthetic data only."""
import argparse, concurrent.futures, gzip, hashlib, json, pathlib, resource, shutil, signal, subprocess, sys, time
R=pathlib.Path(__file__).resolve().parents[1]
p=argparse.ArgumentParser();p.add_argument('--out',type=pathlib.Path,required=True);a=p.parse_args();O=a.out.resolve();O.mkdir(parents=True)
E=R/'target/debug/gatk-rust';jar=R/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar'
sha=hashlib.sha256(jar.read_bytes()).hexdigest();assert sha==json.loads((R/'docs/upstream-lock.json').read_text())['local_jar_sha256']
J=['java','-XX:-UsePerfData','-Xmx512m','-jar',str(jar)];flags=['-OVI','false','--add-output-vcf-command-line','false']
def run(args,original=False,pre=None):
 return subprocess.run((J if original else [str(E)])+list(map(str,args)),capture_output=True,text=True,timeout=240,preexec_fn=pre,**({} if original else {'env':{'PATH':''}}))
def ok(args,original=False):
 q=run(args,original);assert q.returncode==0,q.stderr;return q
def digest(path):
 with path.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def decoded(path):
 with gzip.open(path,'rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
h='##fileformat=VCFv4.2\n##contig=<ID=chr1,length=1000000>\n'+''.join(f'##INFO=<ID={k},Number={n},Type={t},Description="{k}">\n' for k,n,t in [('AC','A','Integer'),('AN','1','Integer'),('AF','A','Float'),('DP','1','Integer')])+''.join(f'##FORMAT=<ID={k},Number={n},Type={t},Description="{k}">\n' for k,n,t in [('GT','1','String'),('AD','R','Integer'),('DP','1','Integer'),('GQ','1','Integer'),('PL','G','Integer')])+'#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tA\tB\tC\n'
def row(i):return f'chr1\t{i}\t'+('x'*256)+f'{i}\tA\tC\t30\tPASS\tAC=1;AN=6;AF=0.167;DP=60\tGT:AD:DP:GQ:PL\t0/1:10,10:20:40:40,0,40\t0/0:20,0:20:40:0,40,80\t0/0:20,0:20:40:0,40,80\n'
s=O/'input.vcf'
with s.open('w') as f:
 f.write(h)
 for i in range(1,250001):f.write(row(i))
small=O/'small.vcf';small.write_text(h+row(1)+row(2))
ref=O/'ref.fa';ref.write_text('>chr1\n'+'A'*1000000+'\n');(O/'ref.fa.fai').write_text('chr1\t1000000\t6\t1000000\t1000001\n');(O/'ref.dict').write_text('@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:1000000\n')
base=['--sample','A','--sample','C','--reference',ref];stream=['--rust-stream-output','true'];wide=['--include-id']
def workflow(source,dest,opts=()):return ['RustVcfWorkflow','-V',source,'-O',dest,*base,*opts]
native=O/'native';metrics=O/'metrics.json';q=subprocess.run([sys.executable,str(R/'scripts/measure_cli.py'),str(metrics),str(E),*map(str,workflow(s,native,[*stream,*wide]))],capture_output=True,text=True,timeout=240);assert q.returncode==0,q.stderr
original=O/'original.vcf.gz';ok(['SelectVariants','-V',s,'-O',original,'-sn','A','-sn','C',*flags],True);ok(['IndexFeatureFile','-I',original],True);ok(['ValidateVariants','-V',original,'-R',ref,'-Xtype','IDS'],True)
fields=sum((['-F',f] for f in ['CHROM','POS','REF','ALT','FILTER','AC','AN','AF','ID']),[])+sum((['-GF',f] for f in ['GT','DP','GQ']),[])+['-ASGF','AD','-SMA']
table=O/'original.tsv';ok(['VariantsToTable','-V',original,'-O',table,*fields],True)
assert decoded(original)==decoded(native/'selected.vcf.gz');assert digest(table)==digest(native/'alleles.tsv');assert table.stat().st_size>64*1024*1024
queries=[]
for region in ['chr1:1-3','chr1:16383-16385','chr1:124999-125002','chr1:249998-250000']:
 outputs=[]
 for label,src in [('native',native/'selected.vcf.gz'),('original',original)]:
  dest=O/(label+region.replace(':','_')+'.vcf');ok(['SelectVariants','-V',src,'-O',dest,'-L',region,*flags],True);outputs.append(digest(dest))
 assert outputs[0]==outputs[1];queries.append(region)
# Existing default output unchanged, including explicit false.
for name,opts in [('default',[]),('false',['--rust-stream-output','false']),('stream',stream)]:ok(workflow(small,O/name,opts))
for name in ['selected.vcf.gz','selected.vcf.gz.tbi','alleles.tsv']:
 assert (O/'default'/name).read_bytes()==(O/'false'/name).read_bytes()==(O/'stream'/name).read_bytes()
# Failure late in input and late in the chain, after intermediate files exist.
late=O/'late.vcf';shutil.copyfile(s,late)
with late.open('a') as f:f.write(row(250001).replace('40,0,40','40,0'))
q=run(workflow(late,O/'late-result',stream));assert q.returncode and not (O/'late-result').exists();late_exit=q.returncode
def limited():
 signal.signal(signal.SIGXFSZ,signal.SIG_IGN);resource.setrlimit(resource.RLIMIT_FSIZE,(4*1024*1024,4*1024*1024))
q=run(workflow(s,O/'write-error',[*stream,*wide]),pre=limited);assert q.returncode>0 and 'VariantsToTable' in q.stderr and not (O/'write-error').exists();write_exit=q.returncode
# Guard the parameter intersection before publishing anything.
guards=[['--interval','chr1:1-2','-ip','1'],['--remove-unused-alternates','true','--filter-expression','DP < 10','--filter-name','Low'],['--known-sites',original],['--filter-expression','DP < 10','--filter-name','Low'],['--genotype-filter-expression','isHet == 1','--genotype-filter-name','Low']]
for i,opts in enumerate(guards):
 dest=O/f'guard-{i}';q=run(workflow(small,dest,[*stream,*opts]));assert q.returncode and not dest.exists()
unindexed=O/'unindexed.vcf.gz';shutil.copyfile(original,unindexed)
q=run(workflow(unindexed,O/'unindexed-input',stream));assert q.returncode and not (O/'unindexed-input').exists()
before={x.name:digest(x) for x in native.iterdir()};assert run(workflow(s,native,stream)).returncode;assert before=={x.name:digest(x) for x in native.iterdir()}
# Two complete producers race; the directory itself is the publication unit.
race=O/'race'
with concurrent.futures.ThreadPoolExecutor(2) as pool:rs=list(pool.map(lambda _:run(workflow(small,race,stream)),range(2)))
assert sorted(q.returncode for q in rs)==[0,2]
assert (race/'alleles.tsv').read_bytes()==(O/'default/alleles.tsv').read_bytes()
arriving=O/'arriving';proc=subprocess.Popen([str(E),*map(str,workflow(s,arriving,[*stream,*wide]))],stdout=subprocess.PIPE,stderr=subprocess.PIPE,env={'PATH':''});deadline=time.monotonic()+10
while not list(O.glob('.gatk-workflow-stage-*')) and proc.poll() is None and time.monotonic()<deadline:time.sleep(.01)
assert proc.poll() is None;arriving.mkdir();(arriving/'sentinel').write_text('another writer');proc.communicate(timeout=240);assert proc.returncode!=0 and sorted(x.name for x in arriving.iterdir())==['sentinel'];assert (arriving/'sentinel').read_text()=='another writer'
assert not list(O.glob('.gatk-workflow-stage-*'))
with gzip.open(native/'selected.vcf.gz','rb') as f:decoded_size=sum(len(line) for line in f)
report={'jar_sha256':sha,'input_records':250000,'input_bytes':s.stat().st_size,'input_sha256':digest(s),'decoded_vcf_bytes':decoded_size,'vcf_sha256':decoded(original),'tsv_bytes':table.stat().st_size,'tsv_sha256':digest(table),'published_sizes':{x.name:x.stat().st_size for x in native.iterdir()},'metrics':json.loads(metrics.read_text()),'original_full_header_records_and_table_equal':True,'real_tabix_queries':queries,'default_false_stream_products_equal':True,'late_PL_failure_exit':late_exit,'table_write_failure_exit':write_exit,'unsupported_combinations':len(guards)+1,'existing_and_arriving_preserved':True,'concurrent_one_winner':True,'stage_cleanup':True}
(O/'results.json').write_text(json.dumps(report,indent=2)+'\n');print('PASS complete streaming workflow, original full output, Tabix and publication guards')
