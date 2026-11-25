#!/usr/bin/env python3
"""Bounded TBI construction, original query oracle and source/output protection."""
import argparse,concurrent.futures,gzip,hashlib,json,pathlib,resource,shutil,signal,subprocess,sys,time
from bam_fixtures import block,bgzf
R=pathlib.Path(__file__).resolve().parents[1];p=argparse.ArgumentParser();p.add_argument('--baseline',type=pathlib.Path,required=True);p.add_argument('--out',type=pathlib.Path,required=True);a=p.parse_args();B=a.baseline.resolve();O=a.out.resolve();O.mkdir(parents=True);E=R/'target/debug/gatk-rust';jar=R/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar';sha=hashlib.sha256(jar.read_bytes()).hexdigest();assert sha==json.loads((R/'docs/upstream-lock.json').read_text())['local_jar_sha256'];J=['java','-XX:-UsePerfData','-Xmx512m','-jar',str(jar)];flags=['-OVI','false','--add-output-vcf-command-line','false']
def run(args,original=False,pre=None):return subprocess.run((J if original else [str(E)])+list(map(str,args)),capture_output=True,text=True,timeout=180,preexec_fn=pre,**({} if original else {'env':{'PATH':''}}))
def ok(args,original=False):
 q=run(args,original);assert q.returncode==0,q.stderr;return q
with gzip.open(B/'stream.vcf.gz','rb') as f:
 decoded_bytes=0;records=0
 for line in f:
  decoded_bytes+=len(line);records+=not line.startswith(b'#')
assert decoded_bytes>64*1024*1024 and records==250000
large=O/'large.vcf.gz';shutil.copyfile(B/'stream.vcf.gz',large);metrics=O/'metrics.json';q=subprocess.run([sys.executable,str(R/'scripts/measure_cli.py'),str(metrics),str(E),'IndexFeatureFile','-I',str(large)],capture_output=True,text=True,timeout=180);assert q.returncode==0,q.stderr
h=b'##fileformat=VCFv4.2\n##contig=<ID=chr2,length=1000000>\n##contig=<ID=chr1,length=1000000>\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n'
rows=[b'chr2\t1\t'+b'x'*100000+b'\tA\tC\t30\tPASS\t.\n',b'chr2\t1\ttie\tA\tG\t30\tPASS\t.\n',b'chr2\t16384\tboundary\tA\tT\t30\tPASS\t.\n',b'chr2\t16385\tnext\tA\tC\t30\tPASS\t.\n',b'chr1\t2\tlast\tA\tT\t30\tPASS\t.']
# Header ends exactly at a member boundary, long line crosses 65536-byte and tiny blocks.
raw=b''.join(rows);boundary=O/'boundary.vcf.gz';boundary.write_bytes(block(h)+block(raw[:65536])+block(raw[65536:65537])+block(raw[65537:])+block(b''));ok(['IndexFeatureFile','-I',boundary])
queries=[]
for name,source,regions in [('large',large,['chr1:1-3','chr1:124999-125002','chr1:249998-250000']),('boundary',boundary,['chr2:1-1','chr2:16384-16385','chr1:2-2'])]:
 oracle=O/(name+'-oracle.vcf.gz');shutil.copyfile(source,oracle);ok(['IndexFeatureFile','-I',oracle],True)
 for region in regions:
  outputs=[]
  for label,v in [('rust',source),('oracle',oracle)]:
   out=O/(name+label+region.replace(':','_')+'.vcf');ok(['SelectVariants','-V',v,'-O',out,'-L',region,*flags],True);outputs.append(out.read_bytes())
  assert outputs[0]==outputs[1];queries.append([name,region])
# Previously produced native TBI should remain byte-identical for small sorted records.
old=R/'tests/work/trim-window-verified/window.vcf.gz';small=O/'old.vcf.gz';shutil.copyfile(old,small);ok(['IndexFeatureFile','-I',small]);assert pathlib.Path(str(small)+'.tbi').read_bytes()==pathlib.Path(str(old)+'.tbi').read_bytes()
valid=large.read_bytes();badrow=b'chr1\t1\tlate\tA\tC\t30\tPASS\t.\n';cases={'unsorted':valid[:-28]+block(badrow)+block(b''),'truncated':valid[:-5],'bad-crc':valid[:-8]+bytes([valid[-8]^1])+valid[-7:],'embedded-empty':valid+block(badrow),'long-line':block(h)+bgzf(b'chr2\t1\t'+b'x'*(1024*1024)+b'\tA\tC\t30\tPASS\t.\n'),'malformed-last':valid[:-28]+block(b'chr1\tbad\tx\tA\tC\t30\tPASS\t.\n')+block(b'')}
guards=[]
for name,data in cases.items():
 source=O/(name+'.vcf.gz');source.write_bytes(data);q=run(['IndexFeatureFile','-I',source]);assert q.returncode!=0 and not pathlib.Path(str(source)+'.tbi').exists();guards.append(name)
# Existing result and symlink never replaced.
index=pathlib.Path(str(large)+'.tbi');saved=index.read_bytes();assert run(['IndexFeatureFile','-I',large]).returncode!=0 and index.read_bytes()==saved
link=O/'link.tbi';link.symlink_to('absent');assert run(['IndexFeatureFile','-I',large,'-O',link]).returncode!=0 and link.is_symlink()
# Disk snapshot write failure cannot leave either source temporary or index.
def limited():
 signal.signal(signal.SIGXFSZ,signal.SIG_IGN);resource.setrlimit(resource.RLIMIT_FSIZE,(32768,32768))
dest=O/'write-error.tbi';q=run(['IndexFeatureFile','-I',large,'-O',dest],pre=limited);assert q.returncode>0 and not dest.exists()
race=O/'race.tbi';args=['IndexFeatureFile','-I',large,'-O',race]
with concurrent.futures.ThreadPoolExecutor(2) as pool:qs=list(pool.map(lambda _:run(args),range(2)))
assert sorted(q.returncode for q in qs)==[0,2] and race.read_bytes()==saved
dest=O/'arriving.tbi';proc=subprocess.Popen([str(E),'IndexFeatureFile','-I',str(large),'-O',str(dest)],stdout=subprocess.PIPE,stderr=subprocess.PIPE,env={'PATH':''});deadline=time.monotonic()+10
while not list(O.glob('.gatk-index-source-*')) and proc.poll() is None and time.monotonic()<deadline:time.sleep(.001)
assert proc.poll() is None;dest.write_bytes(b'other writer');proc.communicate(timeout=180);assert proc.returncode!=0 and dest.read_bytes()==b'other writer'
assert not list(O.glob('.gatk-index-source-*')) and not list(O.glob('.gatk-rust-index-*'))
(O/'results.json').write_text(json.dumps({'jar_sha256':sha,'decoded_large_bytes':decoded_bytes,'records':records,'measurements':json.loads(metrics.read_text()),'original_index_query_matches':queries,'long_line_bytes':100000,'full_65536_block':True,'ties_no_final_newline':True,'old_native_tbi_byte_exact':True,'guards':guards,'snapshot_write_failure':True,'existing_symlink_arriving_protected':True,'race_one_complete_winner':True,'temporary_cleanup':True},indent=2)+'\n');print('PASS streaming TBI >64MiB, six original queries, cross-block boundaries, protection')
