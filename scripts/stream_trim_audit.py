#!/usr/bin/env python3
"""Bounded streaming ALT trimming and reorder, synthetic original comparisons."""
import argparse,concurrent.futures,gzip,hashlib,json,pathlib,subprocess,sys
from bam_fixtures import bgzf
R=pathlib.Path(__file__).resolve().parents[1];p=argparse.ArgumentParser();p.add_argument('--baseline',type=pathlib.Path,required=True);p.add_argument('--out',type=pathlib.Path,required=True);a=p.parse_args();B=a.baseline.resolve();O=a.out.resolve();O.mkdir(parents=True);E=R/'target/debug/gatk-rust';jar=R/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar';sha=hashlib.sha256(jar.read_bytes()).hexdigest();assert sha==json.loads((R/'docs/upstream-lock.json').read_text())['local_jar_sha256'];J=['java','-XX:-UsePerfData','-Xmx512m','-jar',str(jar)];flags=['-OVI','false','--add-output-vcf-command-line','false'];stream=['--rust-stream-output','true'];opts=['-sn','A','-sn','C','--remove-unused-alternates','true',*flags];fields=sum((['-F',f] for f in ['CHROM','POS','REF','ALT','FILTER','AC','AN','AF','ID']),[])+sum((['-GF',f] for f in ['GT','DP','GQ']),[])+['-ASGF','AD','-SMA']
def run(args,java=False):return subprocess.run((J if java else [str(E)])+list(map(str,args)),capture_output=True,text=True,timeout=240,**({} if java else {'env':{'PATH':''}}))
def ok(args,java=False):
 q=run(args,java);assert q.returncode==0,q.stderr;return q
def digest(p):
 with p.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def decoded(p):
 with gzip.open(p,'rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def wf(src,dest,extra=()):return ['RustVcfWorkflow','-V',src,'-O',dest,'--sample','A','--sample','C','--remove-unused-alternates','true','--include-id',*stream,*extra]
small=[]
for name in ['ties2','ties3','ties4','ties8','cross','far']:
 src=B/(name+'.vcf');out=O/(name+'.vcf.gz');ok(['SelectVariants','-V',src,'-O',out,*opts,*stream]);expected=B/(name+'.original.vcf');assert decoded(out)==digest(expected)
 small.append({'case':name,'input_sha256':digest(src),'vcf_sha256':decoded(out)})
# New direct/workflow interval-boundary comparison in both formats. Input POS=1
# matches the request while trimmed output POS=4 lies outside it.
raw=(B/'cross.vcf').read_bytes();intervals=['-L','chr2:1-2'];boundary=[]
for ext in ['vcf','vcf.gz']:
 src=O/('boundary.'+ext);src.write_bytes(bgzf(raw,79) if ext.endswith('gz') else raw);ok(['IndexFeatureFile','-I',src],True);orig=O/('boundary-'+ext+'.original.vcf');ok(['SelectVariants','-V',src,'-O',orig,*opts,*intervals],True)
 out=O/('boundary-'+ext+'.rust.vcf');ok(['SelectVariants','-V',src,'-O',out,*opts,*stream,*intervals]);assert out.read_bytes()==orig.read_bytes();dest=O/('boundary-'+ext+'-workflow');ok(wf(src,dest,intervals));assert decoded(dest/'selected.vcf.gz')==digest(orig);table=O/('boundary-'+ext+'.tsv');ok(['VariantsToTable','-V',orig,'-O',table,*fields],True);assert table.read_bytes()==(dest/'alleles.tsv').read_bytes();boundary.append(ext)
# Sparse windows spanning two dictionary-ordered (nonlexical) contigs.
lines=raw.decode().splitlines();h='\n'.join(s for s in lines if s.startswith('#')).replace('length=2000','length=500000')+'\n';template=next(s for s in lines if not s.startswith('#')).split('\t')
def row(chrom,pos,id,ref,alt):
 c=template.copy();c[0:5]=[chrom,str(pos),id,ref,alt];return '\t'.join(c)+'\n'
src=O/'large.vcf'
with src.open('w') as f:
 f.write(h)
 for chrom in ['chr2','chr1']:
  for i in range(10000):
   pos=1+i*40;tag='x'*600+str(i)
   f.writelines([row(chrom,pos,tag+'s','A'+'C'*20,'A,'+'A'+'C'*19+'T'),row(chrom,pos+1,tag+'b','C','G,T'),row(chrom,pos+20,tag+'t0','C','A,G'),row(chrom,pos+20,tag+'t1','C','A,T'),row(chrom,pos+21,tag+'a','A','C,G')])
dest=O/'large-workflow';m=O/'metrics.json';q=subprocess.run([sys.executable,str(R/'scripts/measure_cli.py'),str(m),str(E),*map(str,wf(src,dest))],capture_output=True,text=True,timeout=240);assert q.returncode==0,q.stderr
orig=O/'large-original.vcf.gz';ok(['SelectVariants','-V',src,'-O',orig,*opts],True);ok(['IndexFeatureFile','-I',orig],True);assert decoded(orig)==decoded(dest/'selected.vcf.gz');table=O/'large-original.tsv';ok(['VariantsToTable','-V',orig,'-O',table,*fields],True);assert digest(table)==digest(dest/'alleles.tsv')
with gzip.open(orig,'rb') as f:
 size=0;records=0
 for line in f:size+=len(line);records+=not line.startswith(b'#')
assert size>64*1024*1024 and records==100000
queries=['chr2:1-22','chr2:399960-400000','chr1:1-22','chr1:399960-400000']
for region in queries:
 qs=[]
 for tag,v in [('rust',dest/'selected.vcf.gz'),('original',orig)]:
  out=O/(tag+region.replace(':','_')+'.vcf');ok(['SelectVariants','-V',v,'-O',out,'-L',region,*flags],True);qs.append(digest(out))
 assert qs[0]==qs[1]
q=run(['SelectVariants','-V',src,'-O',O/'default-too-large.vcf',*opts]);assert q.returncode and '64 MiB' in q.stderr and not (O/'default-too-large.vcf').exists()
# Invalid final row must roll back even after previously flushed contigs/windows.
late=O/'late.vcf';late.write_bytes(src.read_bytes()+row('chr1',400001,'late','A','C,G').replace('60,40,20,30,10,0','60,40').encode());out=O/'late-result';q=run(wf(late,out));assert q.returncode and not out.exists()
# Record-density and text budgets are separate, finite limits.
minimal='##fileformat=VCFv4.2\n##contig=<ID=chr2,length=500000>\n##FORMAT=<ID=GT,Number=1,Type=String,Description="GT">\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tA\tB\tC\n'
guards=[]
for name,count,idtext,error in [('density',100001,'x','100000 pending'),('bytes',100,'x'*100000,'8 MiB pending')]:
 path=O/(name+'.vcf')
 with path.open('w') as f:
  f.write(minimal)
  for _ in range(count):f.write(f'chr2\t1\t{idtext}\tACGT\tA,ACGA\t30\tPASS\t.\tGT\t0/2\t0/0\t0/0\n')
 out=O/(name+'.out.vcf');q=run(['SelectVariants','-V',path,'-O',out,*opts,*stream]);assert q.returncode and error in q.stderr and not out.exists(),q.stderr;guards.append([name,q.returncode])
for name,text in [('unsorted',h+row('chr2',10,'a','A','C,G')+row('chr2',1,'b','ACGT','A,ACGA')),('contig-order',h+row('chr1',1,'a','A','C,G')+row('chr2',1,'b','ACGT','A,ACGA'))]:
 path=O/(name+'.vcf');path.write_text(text);out=O/(name+'.out.vcf');q=run(['SelectVariants','-V',path,'-O',out,*opts,*stream]);assert q.returncode and not out.exists();guards.append([name,q.returncode])
race=O/'race';args=wf(B/'cross.vcf',race)
with concurrent.futures.ThreadPoolExecutor(2) as pool:qs=list(pool.map(lambda _:run(args),range(2)))
assert sorted(q.returncode for q in qs)==[0,2] and decoded(race/'selected.vcf.gz')==digest(B/'cross.original.vcf');before={p.name:digest(p) for p in race.iterdir()};assert run(args).returncode;assert before=={p.name:digest(p) for p in race.iterdir()};assert not list(O.glob('.gatk-workflow-stage-*')) and not list(O.glob('.gatk-select-stream-*'))
(O/'results.json').write_text(json.dumps({'jar_sha256':sha,'frozen_original_small_cases':small,'fresh_original_boundary_formats':boundary,'large':{'input_bytes':src.stat().st_size,'records':records,'decoded_vcf_bytes':size,'vcf_sha256':decoded(orig),'tsv_bytes':table.stat().st_size,'tsv_sha256':digest(table),'metrics':json.loads(m.read_text()),'queries':queries},'default_limit_retained':True,'late_error_no_output':True,'guards':guards,'concurrent_one_winner':True,'existing_preserved':True,'no_staging_left':True},indent=2)+'\n');print('PASS streaming trim: original coordinate windows, >64MiB and bounded density')
