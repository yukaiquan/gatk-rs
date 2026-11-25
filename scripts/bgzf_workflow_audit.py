#!/usr/bin/env python3
"""Streamed BGZF full scan, two independent size axes and publication checks."""
import argparse,concurrent.futures,gzip,hashlib,json,pathlib,resource,shutil,signal,subprocess,sys,time
from bam_fixtures import block
R=pathlib.Path(__file__).resolve().parents[1];p=argparse.ArgumentParser();p.add_argument('--out',type=pathlib.Path,required=True);p.add_argument('--large-source',type=pathlib.Path,required=True);p.add_argument('--wide-source',type=pathlib.Path,required=True);a=p.parse_args();O=a.out.resolve();O.mkdir(parents=True);E=R/'target/debug/gatk-rust';jar=R/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar';sha=hashlib.sha256(jar.read_bytes()).hexdigest();assert sha==json.loads((R/'docs/upstream-lock.json').read_text())['local_jar_sha256'];J=['java','-XX:-UsePerfData','-Xmx512m','-jar',str(jar)];flags=['-OVI','false','--add-output-vcf-command-line','false'];stream=['--rust-stream-output','true'];fields=sum((['-F',f] for f in ['CHROM','POS','REF','ALT','FILTER','AC','AN','AF','ID']),[])+sum((['-GF',f] for f in ['GT','DP','GQ']),[])+['-ASGF','AD','-SMA']
def run(args,original=False,pre=None):return subprocess.run((J if original else [str(E)])+list(map(str,args)),capture_output=True,text=True,timeout=240,preexec_fn=pre,**({} if original else {'env':{'PATH':''}}))
def ok(args,original=False):
 q=run(args,original);assert q.returncode==0,q.stderr;return q
def digest(p):
 with p.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def decoded(p):
 with gzip.open(p,'rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def wf(src,out,samples):return ['RustVcfWorkflow','-V',src,'-O',out,*sum((['--sample',s] for s in samples),[]),*stream,'--include-id']
cases=[]
for name,source,samples,chunk,regions in [('large',a.large_source,['A','C'],60000,['chr1:1-3','chr1:124999-125002','chr1:249998-250000']),('wide',a.wide_source,['S0000','S0665'],4096,['chr1:10-10','chr1:20-30'])]:
 src=O/(name+'.vcf.gz')
 with source.open('rb') as inp,src.open('wb') as out:
  while data:=inp.read(chunk):out.write(block(data))
  out.write(block(b''))
 ok(['IndexFeatureFile','-I',src],True)
 dest=O/(name+'-workflow');metrics=O/(name+'-metrics.json');q=subprocess.run([sys.executable,str(R/'scripts/measure_cli.py'),str(metrics),str(E),*map(str,wf(src,dest,samples))],capture_output=True,text=True,timeout=240);assert q.returncode==0,q.stderr
 original=O/(name+'-original.vcf.gz');opts=sum((['-sn',s] for s in samples),[]);ok(['SelectVariants','-V',src,'-O',original,*opts,*flags],True);ok(['IndexFeatureFile','-I',original],True);ok(['ValidateVariants','-V',original,'-Xtype','REF','-Xtype','IDS'],True)
 table=O/(name+'-original.tsv');ok(['VariantsToTable','-V',original,'-O',table,*fields],True);assert decoded(original)==decoded(dest/'selected.vcf.gz');assert digest(table)==digest(dest/'alleles.tsv')
 direct=O/(name+'-direct.vcf.gz');ok(['SelectVariants','-V',src,'-O',direct,*opts,*flags,*stream]);assert decoded(direct)==decoded(original)
 for region in regions:
  qs=[]
  for label,v in [('rust',dest/'selected.vcf.gz'),('original',original)]:
   out=O/(name+label+region.replace(':','_')+'.vcf');ok(['SelectVariants','-V',v,'-O',out,'-L',region,*flags],True);qs.append(digest(out))
  assert qs[0]==qs[1]
 with source.open() as f:
  records=0;sample_count=0
  for line in f:
   if line.startswith('#CHROM'):sample_count=len(line.rstrip().split('\t'))-9
   elif not line.startswith('#'):records+=1
 assert (records,sample_count)==((250000,3) if name=='large' else (3,666))
 cases.append({'case':name,'records':records,'input_samples':sample_count,'plain_source_sha256':digest(source),'plain_source_bytes':source.stat().st_size,'compressed_source_bytes':src.stat().st_size,'full_decoded_output_sha256':decoded(original),'tsv_bytes':table.stat().st_size,'tsv_sha256':digest(table),'metrics':json.loads(metrics.read_text()),'actual_index_queries':regions})
# Full 666-sample table, independently of the two-sample workflow projection.
src=O/'wide.vcf.gz';wide_fields=sum((['-F',f] for f in ['CHROM','POS','ID','REF','ALT']),[])+sum((['-GF',f] for f in ['GT','AD','DP','GQ','PL']),[])
for original in [False,True]:ok(['VariantsToTable','-V',src,'-O',O/f'full-wide-{original}.tsv',*wide_fields,*([] if original else stream)],original)
assert (O/'full-wide-False.tsv').read_bytes()==(O/'full-wide-True.tsv').read_bytes()
raw=src.read_bytes();idx=pathlib.Path(str(src)+'.tbi').read_bytes();starts=[];i=0
while i<len(raw):starts.append(i);i+=int.from_bytes(raw[i+16:i+18],'little')+1
bad=bytearray(raw);bad[starts[-1]-8]^=1
fake=O/'plain-as-gzip.vcf.gz';fake.write_bytes(a.wide_source.read_bytes());pathlib.Path(str(fake)+'.tbi').write_bytes(idx)
variants={'no-index':raw,'bad-index':raw,'gzip':gzip.compress(a.wide_source.read_bytes(),mtime=0),'late-data-crc':bytes(bad),'eof-crc':raw[:-8]+bytes([raw[-8]^1])+raw[-7:],'truncated':raw[:-5],'missing-eof':raw[:-28],'embedded-eof':raw+block(b'chr1\t40\t.\tA\tC\t30\tPASS\t.\n'),'late-bad-record':raw[:-28]+block(b'chr1\t40\tbroken\n')+block(b'')}
guards=[]
for name,data in variants.items():
 inp=O/(name+'.vcf.gz');inp.write_bytes(data)
 if name!='no-index':pathlib.Path(str(inp)+'.tbi').write_bytes(b'bad' if name=='bad-index' else idx)
for name,inp in [(name,O/(name+'.vcf.gz')) for name in variants]+[('suffix-mismatch',fake)]:
 for mode in ['select','workflow']:
  dest=O/(name+('-result' if mode=='workflow' else '-result.vcf.gz'));args=wf(inp,dest,['S0000','S0665']) if mode=='workflow' else ['SelectVariants','-V',inp,'-O',dest,'-sn','S0000','-sn','S0665',*flags,*stream];q=run(args);assert q.returncode and not dest.exists(),(name,mode,q.stderr);guards.append([name,mode,q.returncode])
# No source overwrite and no old result overwrite; supported default reader unchanged.
saved=digest(src);q=run(['SelectVariants','-V',src,'-O',src,'-sn','S0000',*flags,*stream]);assert q.returncode and digest(src)==saved
small=O/'small.vcf.gz'
with a.large_source.open('rb') as f:
 lines=[]
 for line in f:
  lines.append(line)
  if not line.startswith(b'#'):break
small.write_bytes(block(b''.join(lines))+block(b''));ok(['IndexFeatureFile','-I',small],True)
for flag in [False,True]:ok(['SelectVariants','-V',small,'-O',O/f'default-{flag}.vcf','-sn','A','-sn','C',*flags,'--rust-stream-output',str(flag).lower()])
assert (O/'default-False.vcf').read_bytes()==(O/'default-True.vcf').read_bytes()
race=O/'race'
with concurrent.futures.ThreadPoolExecutor(2) as ex:rs=list(ex.map(lambda _:run(wf(src,race,['S0000','S0665'])),range(2)))
assert sorted(q.returncode for q in rs)==[0,2];before={p.name:digest(p) for p in race.iterdir()};assert run(wf(src,race,['S0000','S0665'])).returncode;assert before=={p.name:digest(p) for p in race.iterdir()}
def limited():
 signal.signal(signal.SIGXFSZ,signal.SIG_IGN);resource.setrlimit(resource.RLIMIT_FSIZE,(4*1024*1024,4*1024*1024))
dest=O/'write-error';q=run(wf(O/'large.vcf.gz',dest,['A','C']),pre=limited);assert q.returncode and 'VariantsToTable' in q.stderr and not dest.exists()
assert not list(O.glob('.gatk-workflow-stage-*')) and not list(O.glob('.gatk-select-stream-*'))
(O/'results.json').write_text(json.dumps({'jar_sha256':sha,'cases':cases,'unprojected_666_columns':len((O/'full-wide-False.tsv').read_text().splitlines()[0].split('\t')),'unprojected_table_sha256':digest(O/'full-wide-False.tsv'),'guards':guards,'same_source_preserved':True,'default_small_equal':True,'concurrent_one_winner':True,'existing_preserved':True,'final_table_write_failure_no_output':True,'no_temporary_files':True},indent=2)+'\n');print('PASS BGZF workflow and direct select, two size axes, full original and rejection guards')
