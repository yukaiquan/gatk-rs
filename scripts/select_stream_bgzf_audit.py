#!/usr/bin/env python3
"""Native streaming BGZF >64 MiB oracle, interoperability and failure protection."""
import argparse, concurrent.futures, gzip, hashlib, json, pathlib, resource, signal, subprocess, sys, time
R=pathlib.Path(__file__).resolve().parents[1];p=argparse.ArgumentParser();p.add_argument('--baseline',type=pathlib.Path,required=True);p.add_argument('--out',type=pathlib.Path,required=True);a=p.parse_args();B=a.baseline.resolve();O=a.out.resolve();O.mkdir(parents=True);E=R/'target/debug/gatk-rust';jar=R/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar';sha=hashlib.sha256(jar.read_bytes()).hexdigest();assert sha==json.loads((R/'docs/upstream-lock.json').read_text())['local_jar_sha256'];J=['java','-XX:-UsePerfData','-Xmx512m','-jar',str(jar)];flags=['-OVI','false','--add-output-vcf-command-line','false'];opts=['-sn','A','-sn','C',*flags];s=B/'large.vcf';out=O/'stream.vcf.gz'
def run(args,original=False,pre=None):return subprocess.run((J if original else [str(E)])+list(map(str,args)),capture_output=True,text=True,timeout=180,preexec_fn=pre,**({} if original else {'env':{'PATH':''}}))
def ok(args,original=False):
 q=run(args,original);assert q.returncode==0,q.stderr;return q

def digest(path,compressed=False):
 with (gzip.open(path,'rb') if compressed else path.open('rb')) as f:
  h=hashlib.sha256();n=0
  while chunk:=f.read(65536):h.update(chunk);n+=len(chunk)
 return h.hexdigest(),n
original=O/'original.vcf';ok(['SelectVariants','-V',s,'-O',original,*opts],True);expected=digest(original);assert expected[1]>64*1024*1024
metrics=O/'metrics.json';args=[str(E),'SelectVariants','-V',str(s),'-O',str(out),*opts,'--rust-stream-output','true'];q=subprocess.run([sys.executable,str(R/'scripts/measure_cli.py'),str(metrics),*args],capture_output=True,text=True,timeout=180);assert q.returncode==0,q.stderr;assert digest(out,True)==expected
# Inspect every block, terminal EOF and cross-block record boundaries.
eof=bytes.fromhex('1f8b08040000000000ff0600424302001b0003000000000000000000');blocks=0;empty=0;cross=0;decoded=0
with out.open('rb') as f:
 while header:=f.read(18):
  assert len(header)==18 and header[:4]==bytes([31,139,8,4]) and header[12:16]==b'BC\x02\x00';size=int.from_bytes(header[16:18],'little')+1;body=f.read(size-18);assert len(body)==size-18;payload=gzip.decompress(header+body);decoded+=len(payload);blocks+=1
  if not payload:assert header+body==eof and not f.read(1);empty+=1
  elif not payload.endswith(b'\n'):cross+=1
assert empty==1 and decoded==expected[1] and cross>0
# Native index limits remain unchanged; original independent index handles this output.
q=run(['IndexFeatureFile','-I',out]);assert q.returncode!=0 and not pathlib.Path(str(out)+'.tbi').exists()
ok(['IndexFeatureFile','-I',out],True)
originalz=O/'original.vcf.gz';ok(['SelectVariants','-V',s,'-O',originalz,*opts],True);ok(['IndexFeatureFile','-I',originalz],True)
for region in ['chr1:1-3','chr1:124999-125002','chr1:249998-250000']:
 outputs=[]
 for label,source in [('rust',out),('original',originalz)]:
  d=O/(label+region.replace(':','_')+'.vcf');ok(['SelectVariants','-V',source,'-O',d,'-L',region,*flags],True);outputs.append(digest(d))
 assert outputs[0]==outputs[1]
# Small compressed bytes match the original whole-buffer Rust encoder exactly.
for label,extra in [('default',[]),('stream',['--rust-stream-output','true'])]:ok(['SelectVariants','-V',B/'small.vcf','-O',O/('small-'+label+'.vcf.gz'),*opts,*extra])
assert (O/'small-default.vcf.gz').read_bytes()==(O/'small-stream.vcf.gz').read_bytes()
dest=O/'late.vcf.gz';q=run(['SelectVariants','-V',B/'late.vcf','-O',dest,*opts,'--rust-stream-output','true']);assert q.returncode!=0 and not dest.exists()
def limited():
 signal.signal(signal.SIGXFSZ,signal.SIG_IGN);resource.setrlimit(resource.RLIMIT_FSIZE,(32768,32768))
dest=O/'write-error.vcf.gz';q=run(['SelectVariants','-V',s,'-O',dest,*opts,'--rust-stream-output','true'],pre=limited);assert q.returncode>0 and not dest.exists();write_exit=q.returncode
race=O/'race.vcf.gz';raceargs=['SelectVariants','-V',s,'-O',race,*opts,'--rust-stream-output','true']
with concurrent.futures.ThreadPoolExecutor(2) as pool:qs=list(pool.map(lambda _:run(raceargs),range(2)))
assert sorted(q.returncode for q in qs)==[0,2] and digest(race,True)==expected
prior=digest(race);assert run(raceargs).returncode!=0 and digest(race)==prior
dest=O/'arriving.vcf.gz';proc=subprocess.Popen([str(E),'SelectVariants','-V',str(s),'-O',str(dest),*opts,'--rust-stream-output','true'],stdout=subprocess.PIPE,stderr=subprocess.PIPE,env={'PATH':''});deadline=time.monotonic()+10
while not list(O.glob('.gatk-select-stream-*')) and proc.poll() is None and time.monotonic()<deadline:time.sleep(.01)
assert proc.poll() is None;dest.write_bytes(b'other writer');proc.communicate(timeout=180);assert proc.returncode!=0 and dest.read_bytes()==b'other writer'
for name,extra in [('trim',['--remove-unused-alternates','true']),('interval',['-L','chr1:1-2'])]:
 dest=O/(name+'.vcf.gz');q=run(['SelectVariants','-V',B/'small.vcf','-O',dest,*opts,'--rust-stream-output','true',*extra]);assert q.returncode!=0 and not dest.exists()
for label,extra in [('empty-default',[]),('empty-stream',['--rust-stream-output','true'])]:ok(['SelectVariants','-V',B/'small.vcf','-O',O/(label+'.vcf.gz'),*opts,'-select-type','INDEL',*extra])
assert (O/'empty-default.vcf.gz').read_bytes()==(O/'empty-stream.vcf.gz').read_bytes()
assert not list(O.glob('.gatk-select-stream-*'))
(O/'results.json').write_text(json.dumps({'jar_sha256':sha,'input_sha256':digest(s)[0],'decoded_bytes':expected[1],'decoded_sha256':expected[0],'encoded_bytes':out.stat().st_size,'blocks':blocks,'terminal_eof_blocks':empty,'cross_record_block_ends':cross,'measurements':json.loads(metrics.read_text()),'original_full_vcf_exact':True,'original_tabix_queries':3,'native_large_index_still_rejects':True,'small_and_header_only_bgzf_byte_parity':True,'late_error_no_output':True,'write_error_exit':write_exit,'two_producers_one_complete_winner':True,'arriving_and_existing_destinations_preserved':True,'trim_interval_reject':True,'no_temporaries':True},indent=2)+'\n');print('PASS native BGZF >64MiB, original full output/Tabix, failure and competition')
