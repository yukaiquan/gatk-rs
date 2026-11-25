#!/usr/bin/env python3
"""Additional synthetic streaming output guards, including injected write failure."""
import argparse,json,pathlib,resource,signal,subprocess
R=pathlib.Path(__file__).resolve().parents[1];p=argparse.ArgumentParser();p.add_argument('--baseline',type=pathlib.Path,required=True);p.add_argument('--out',type=pathlib.Path,required=True);a=p.parse_args();B=a.baseline.resolve();O=a.out.resolve();O.mkdir();E=R/'target/debug/gatk-rust';opts=['-sn','A','-sn','C','-OVI','false','--add-output-vcf-command-line','false','--rust-stream-output','true']
def run(source,dest,extra=(),pre=None):return subprocess.run([str(E),'SelectVariants','-V',str(source),'-O',str(dest),*opts,*extra],capture_output=True,text=True,env={'PATH':''},preexec_fn=pre,timeout=120)
def limit():
 signal.signal(signal.SIGXFSZ,signal.SIG_IGN);resource.setrlimit(resource.RLIMIT_FSIZE,(1048576,1048576))
dest=O/'write-error.vcf';q=run(B/'large.vcf',dest,pre=limit);assert q.returncode>0 and not dest.exists() and not list(O.glob('.gatk-select-stream-*')),q.stderr
write_exit=q.returncode
checks=['injected-write-failure']
for label,dest in [('directory',O/'directory.vcf'),('symlink',O/'link.vcf'),('sidecar',O/'sidecar.vcf'),('compressed-output',O/'output.vcf.gz')]:
 if label=='directory':dest.mkdir()
 if label=='symlink':dest.symlink_to('missing.vcf')
 if label=='sidecar':pathlib.Path(str(dest)+'.tbi').write_text('existing-index')
 q=run(B/'small.vcf',dest);assert q.returncode!=0
 if label=='directory':assert dest.is_dir()
 elif label=='symlink':assert dest.is_symlink()
 else:assert not dest.exists()
 checks.append(label)
# gzip magic disguised under .vcf, and normal compressed extension, both rejected.
for name in ['compressed.vcf','compressed.vcf.gz']:
 source=O/name;source.write_bytes((B/'rust.vcf.gz').read_bytes()[:100]);dest=O/(name+'.out.vcf');assert run(source,dest).returncode!=0 and not dest.exists();checks.append(name)
# Explicit false retains the old byte-exact small output, including ordinary no-subset output.
dest=O/'false.vcf';q=subprocess.run([str(E),'SelectVariants','-V',str(B/'small.vcf'),'-O',str(dest),*opts[:-2],'--rust-stream-output','false'],capture_output=True,text=True);assert q.returncode==0 and dest.read_bytes()==(B/'small-default.vcf').read_bytes();checks.append('explicit-false')
for mode in ['default','stream']:
 dest=O/(mode+'-raw.vcf');args=[str(E),'SelectVariants','-V',str(B/'small.vcf'),'-O',str(dest),'-OVI','false','--add-output-vcf-command-line','false']
 if mode=='stream':args+=['--rust-stream-output','true']
 q=subprocess.run(args,capture_output=True,text=True);assert q.returncode==0,q.stderr
assert (O/'default-raw.vcf').read_bytes()==(O/'stream-raw.vcf').read_bytes();checks.append('raw-default-parity')
assert not list(O.glob('.gatk-select-stream-*'));(O/'results.json').write_text(json.dumps({'checks':checks,'all_passed':True,'write_error_exit':write_exit,'temporary_cleanup':True},indent=2)+'\n');print('PASS',len(checks),'streaming safety/default checks')
