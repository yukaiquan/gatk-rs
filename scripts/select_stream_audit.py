#!/usr/bin/env python3
"""Synthetic >64 MiB ordinary-VCF output, original oracle and publication tests."""
import argparse, concurrent.futures, hashlib, json, pathlib, subprocess, sys, shutil, time
from bam_fixtures import block
R=pathlib.Path(__file__).resolve().parents[1]
p=argparse.ArgumentParser();p.add_argument('--out',type=pathlib.Path,required=True);a=p.parse_args();O=a.out.resolve();O.mkdir(parents=True)
E=R/'target/debug/gatk-rust';jar=R/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar';sha=hashlib.sha256(jar.read_bytes()).hexdigest();assert sha==json.loads((R/'docs/upstream-lock.json').read_text())['local_jar_sha256']
J=['java','-XX:-UsePerfData','-Xmx512m','-jar',str(jar)];flags=['-OVI','false','--add-output-vcf-command-line','false'];opts=['-sn','A','-sn','C',*flags]
def run(args,original=False):
 return subprocess.run((J if original else [str(E)])+list(map(str,args)),capture_output=True,text=True,timeout=180,**({} if original else {'env':{'PATH':''}}))
def ok(args,original=False):
 q=run(args,original);assert q.returncode==0,q.stderr;return q
h='##fileformat=VCFv4.2\n##contig=<ID=chr1,length=1000000>\n'+''.join(f'##INFO=<ID={k},Number={n},Type={t},Description="{k}">\n' for k,n,t in [('AC','A','Integer'),('AN','1','Integer'),('AF','A','Float'),('DP','1','Integer')])+''.join(f'##FORMAT=<ID={k},Number={n},Type={t},Description="{k}">\n' for k,n,t in [('GT','1','String'),('AD','R','Integer'),('DP','1','Integer'),('GQ','1','Integer'),('PL','G','Integer')])+'#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tA\tB\tC\n'
def row(i):return f'chr1\t{i}\t'+('x'*192)+f'{i}\tA\tC\t30\tPASS\tAC=1;AN=6;AF=0.167;DP=60\tGT:AD:DP:GQ:PL\t0/1:10,10:20:40:40,0,40\t0/0:20,0:20:40:0,40,80\t0/0:20,0:20:40:0,40,80\n'
s=O/'large.vcf'
with s.open('w') as f:
 f.write(h)
 for i in range(1,250001):f.write(row(i))
original=O/'original.vcf';ok(['SelectVariants','-V',s,'-O',original,*opts],True)
assert original.stat().st_size>64*1024*1024
out=O/'stream.vcf';metrics=O/'metrics.json';args=[str(E),'SelectVariants','-V',str(s),'-O',str(out),*opts,'--rust-stream-output','true'];q=subprocess.run([sys.executable,str(R/'scripts/measure_cli.py'),str(metrics),*args],capture_output=True,text=True,timeout=180);assert q.returncode==0,q.stderr
def digest(p):
 with p.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
assert digest(out)==digest(original)
q=run(['SelectVariants','-V',s,'-O',O/'default.vcf',*opts]);assert q.returncode!=0 and '64 MiB' in q.stderr and not (O/'default.vcf').exists()
# Test instrumentation compresses ordinary outputs; native BGZF output/index limits are unchanged.
queries=[]
for label,source in [('rust',out),('original',original)]:
 z=O/(label+'.vcf.gz')
 with source.open('rb') as src,z.open('wb') as dst:
  while chunk:=src.read(60000):dst.write(block(chunk))
  dst.write(block(b''))
 ok(['IndexFeatureFile','-I',z],True)
 for region in ['chr1:1-3','chr1:124999-125002','chr1:249998-250000']:
  dest=O/(label+region.replace(':','_')+'.vcf');ok(['SelectVariants','-V',z,'-O',dest,'-L',region,*flags],True)
  if label=='rust':queries.append(digest(dest))
  else:assert digest(dest)==queries[['chr1:1-3','chr1:124999-125002','chr1:249998-250000'].index(region)]
# Preserve small-file/default semantics via the same parser and projection.
small=O/'small.vcf';small.write_text(h+row(1)+row(2));ok(['SelectVariants','-V',small,'-O',O/'small-default.vcf',*opts]);ok(['SelectVariants','-V',small,'-O',O/'small-stream.vcf',*opts,'--rust-stream-output','true']);assert digest(O/'small-default.vcf')==digest(O/'small-stream.vcf')
late=O/'late.vcf';shutil.copyfile(s,late)
with late.open('a') as f:f.write(row(250001).replace('40,0,40','40,0'))
q=run(['SelectVariants','-V',late,'-O',O/'late-output.vcf',*opts,'--rust-stream-output','true']);assert q.returncode!=0 and not (O/'late-output.vcf').exists()
prior=digest(out);assert run(['SelectVariants','-V',s,'-O',out,*opts,'--rust-stream-output','true']).returncode!=0 and digest(out)==prior
# Two complete readers compete at no-replace publication.
race=O/'race.vcf';raceargs=['SelectVariants','-V',s,'-O',race,*opts,'--rust-stream-output','true']
with concurrent.futures.ThreadPoolExecutor(2) as pool:qs=list(pool.map(lambda _:run(raceargs),range(2)))
assert sorted(q.returncode for q in qs)==[0,2] and digest(race)==prior
# Destination appears during traversal: publisher must not replace it.
dest=O/'arriving.vcf';proc=subprocess.Popen([str(E),'SelectVariants','-V',str(s),'-O',str(dest),*opts,'--rust-stream-output','true'],stdout=subprocess.PIPE,stderr=subprocess.PIPE,env={'PATH':''});deadline=time.monotonic()+10
while not list(O.glob('.gatk-select-stream-*.tmp')) and proc.poll() is None and time.monotonic()<deadline:time.sleep(.01)
assert proc.poll() is None;dest.write_text('other writer');_,err=proc.communicate(timeout=180);assert proc.returncode!=0 and dest.read_text()=='other writer'
guards=[]
for name,extra in [('trim-padding',['--remove-unused-alternates','true','-ip','1']),('interval-without-index',['-L','chr1:1-2'])]:
 dest=O/(name+'.vcf');q=run(['SelectVariants','-V',small,'-O',dest,*opts,'--rust-stream-output','true',*extra]);assert q.returncode!=0 and not dest.exists();guards.append(name)
for name,source in [('long-line',h+row(1).replace('x'*192,'x'*(1024*1024))),('large-header','##fileformat=VCFv4.2\n'+('##comment='+('a'*1000)+'\n')*8400+h.split('\n',1)[1]+row(1))]:
 inp=O/(name+'.vcf');inp.write_text(source);dest=O/(name+'-output.vcf');q=run(['SelectVariants','-V',inp,'-O',dest,*opts,'--rust-stream-output','true']);assert q.returncode!=0 and not dest.exists();guards.append(name)
assert not list(O.glob('.gatk-select-stream-*.tmp'))
(O/'results.json').write_text(json.dumps({'jar_sha256':sha,'records':250000,'input_bytes':s.stat().st_size,'output_bytes':out.stat().st_size,'complete_original_vcf_sha256':prior,'measurements':json.loads(metrics.read_text()),'tabix_queries':3,'small_default_exact':True,'late_bad_PL_no_output':True,'existing_preserved':True,'race_one_complete_winner':True,'arriving_destination_preserved':True,'guards':guards,'temporary_cleanup':True},indent=2)+'\n');print('PASS stream full original >64MiB, Tabix, late errors, two destination races, bounds')
