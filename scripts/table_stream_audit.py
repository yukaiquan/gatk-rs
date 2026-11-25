#!/usr/bin/env python3
"""Bounded TSV staging with full original output and failure/race acceptance."""
import argparse,concurrent.futures,gzip,hashlib,json,pathlib,resource,shutil,signal,subprocess,sys,time
from bam_fixtures import block
R=pathlib.Path(__file__).resolve().parents[1];p=argparse.ArgumentParser();p.add_argument('--baseline',type=pathlib.Path,required=True);p.add_argument('--out',type=pathlib.Path,required=True);a=p.parse_args();B=a.baseline.resolve();O=a.out.resolve();O.mkdir(parents=True);E=R/'target/debug/gatk-rust';jar=R/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar';sha=hashlib.sha256(jar.read_bytes()).hexdigest();assert sha==json.loads((R/'docs/upstream-lock.json').read_text())['local_jar_sha256'];J=['java','-XX:-UsePerfData','-Xmx512m','-jar',str(jar)];s=B/'large.vcf.gz';fields=sum((['-F',f] for f in ['CHROM','POS','ID','REF','ALT','FILTER','AC','AN','AF','DP']),[])+sum((['-GF',f] for f in ['GT','AD','DP','GQ','PL']),[]);stream=['--rust-stream-output','true']
def run(args,original=False,pre=None):return subprocess.run((J if original else [str(E)])+list(map(str,args)),capture_output=True,text=True,timeout=180,preexec_fn=pre,**({} if original else {'env':{'PATH':''}}))
def ok(args,original=False):
 q=run(args,original);assert q.returncode==0,q.stderr;return q
def digest(path):
 with path.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
original=O/'original.tsv';ok(['VariantsToTable','-V',s,'-O',original,*fields],True);assert original.stat().st_size>64*1024*1024
out=O/'stream.tsv';metrics=O/'metrics.json';q=subprocess.run([sys.executable,str(R/'scripts/measure_cli.py'),str(metrics),str(E),'VariantsToTable','-V',str(s),'-O',str(out),*fields,*stream],capture_output=True,text=True,timeout=180);assert q.returncode==0,q.stderr;assert digest(out)==digest(original)
q=run(['VariantsToTable','-V',s,'-O',O/'old.tsv',*fields,'--rust-stream-output','false']);assert q.returncode!=0 and '64 MiB' in q.stderr and not (O/'old.tsv').exists()
# Replay independently frozen original small table cases through the new actual entry.
prior=R/'tests/work/table-ad-verified';d=json.loads((prior/'results.json').read_text());checks=[]
for c in d['cases']:
 source=next(x for x in (prior/c['case']).glob('input.vcf*') if not x.name.endswith('.tbi'));assert digest(source)==c['input_sha256'];dest=O/(c['case']+'.tsv');q=run(['VariantsToTable','-V',source,'-O',dest,*c['args'],*stream]);j=c['original'];assert q.returncode==j['exit'] and q.stdout==j['stdout'];assert dest.read_text()==j['table'] if q.returncode==0 else not dest.exists();checks.append(c['case'])
source=prior/'split/input.vcf';extra=[]
for name,opts in [('interval',['-L','chr1:10-10','-F','POS','-F','ALT','-GF','GT','-SMA']),('auto',[]),('molten',['-F','POS','-F','AC','-GF','GT','--moltenize']),('split-molten',['-F','POS','-F','ALT','-GF','GT','-SMA','--moltenize'])]:
 outputs=[]
 case_source=prior/'compressed/input.vcf.gz' if name=='interval' else source
 for original_mode in [False,True]:
  dest=O/(name+str(original_mode)+'.tsv');ok(['VariantsToTable','-V',case_source,'-O',dest,*opts,*([] if original_mode else stream)],original_mode);outputs.append(dest.read_bytes())
 assert outputs[0]==outputs[1];extra.append(name)
raw=s.read_bytes();last=gzip.decompress(raw).splitlines()[-1];last=last.replace(b'0/1:',b'7/8:',1);late=O/'late.vcf.gz';late.write_bytes(raw[:-28]+block(last+b'\n')+block(b''));shutil.copyfile(pathlib.Path(str(s)+'.tbi'),pathlib.Path(str(late)+'.tbi'))
for label,path in [('late-GT',late),('tail-crc',O/'crc.vcf.gz'),('bad-index',O/'bad-index.vcf.gz')]:
 if label=='tail-crc':path.write_bytes(raw[:-8]+bytes([raw[-8]^1])+raw[-7:]);shutil.copyfile(pathlib.Path(str(s)+'.tbi'),pathlib.Path(str(path)+'.tbi'))
 if label=='bad-index':path.write_bytes(raw);pathlib.Path(str(path)+'.tbi').write_bytes(b'invalid')
 dest=O/(label+'.tsv');q=run(['VariantsToTable','-V',path,'-O',dest,*fields,*stream]);assert q.returncode!=0 and not dest.exists()
def limited():
 signal.signal(signal.SIGXFSZ,signal.SIG_IGN);resource.setrlimit(resource.RLIMIT_FSIZE,(1048576,1048576))
dest=O/'write-error.tsv';q=run(['VariantsToTable','-V',s,'-O',dest,*fields,*stream],pre=limited);assert q.returncode>0 and not dest.exists();write_exit=q.returncode
race=O/'race.tsv';args=['VariantsToTable','-V',s,'-O',race,*fields,*stream]
with concurrent.futures.ThreadPoolExecutor(2) as pool:qs=list(pool.map(lambda _:run(args),range(2)))
assert sorted(q.returncode for q in qs)==[0,2] and digest(race)==digest(out)
prior_hash=digest(race);assert run(args).returncode!=0 and digest(race)==prior_hash
dest=O/'arriving.tsv';proc=subprocess.Popen([str(E),'VariantsToTable','-V',str(s),'-O',str(dest),*fields,*stream],stdout=subprocess.PIPE,stderr=subprocess.PIPE,env={'PATH':''});deadline=time.monotonic()+10
while not list(O.glob('.gatk-select-stream-*')) and proc.poll() is None and time.monotonic()<deadline:time.sleep(.01)
assert proc.poll() is None;dest.write_text('other writer');proc.communicate(timeout=180);assert proc.returncode!=0 and dest.read_text()=='other writer'
# Explicit expansion guards before rendering a potentially huge table header.
dest=O/'too-many-fields.tsv';q=run(['VariantsToTable','-V',source,'-O',dest,*(['-F','ID']*1025),*stream]);assert q.returncode!=0 and not dest.exists()
for ext in ['tsv.gz','vcf','txt']:
 dest=O/('wrong.'+ext);assert run(['VariantsToTable','-V',source,'-O',dest,*stream]).returncode!=0 and not dest.exists()
assert not list(O.glob('.gatk-select-stream-*'))
(O/'results.json').write_text(json.dumps({'jar_sha256':sha,'full_original_tsv_bytes':out.stat().st_size,'full_original_tsv_sha256':digest(out),'metrics':json.loads(metrics.read_text()),'explicit_false_retains_64MiB_limit':True,'small_oracle_cases':checks,'fresh_original_cases':extra,'late_GT_crc_index_reject_no_output':True,'injected_write_error_exit':write_exit,'two_producers_one_winner':True,'existing_arriving_targets_preserved':True,'field_and_extension_guards':True,'no_temporary_files':True},indent=2)+'\n');print('PASS streamed wide TSV; exact original and small/SMA cases; failure and race guards')
