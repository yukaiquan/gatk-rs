#!/usr/bin/env python3
"""Bounded genotype filtration through actual staged workflow; synthetic only."""
import argparse,concurrent.futures,gzip,hashlib,json,pathlib,resource,signal,subprocess,sys
from bam_fixtures import block,bgzf
R=pathlib.Path(__file__).resolve().parents[1];p=argparse.ArgumentParser();p.add_argument('--baseline',type=pathlib.Path,required=True);p.add_argument('--out',type=pathlib.Path,required=True);a=p.parse_args();O=a.out.resolve();O.mkdir(parents=True);E=R/'target/debug/gatk-rust';jar=R/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar';sha=hashlib.sha256(jar.read_bytes()).hexdigest();assert sha==json.loads((R/'docs/upstream-lock.json').read_text())['local_jar_sha256'];J=['java','-XX:-UsePerfData','-Xmx512m','-jar',str(jar)];flags=['-OVI','false','--add-output-vcf-command-line','false'];stream=['--rust-stream-output','true'];gp=['--genotype-filter-expression','DP < 10','--genotype-filter-name','LowDP','--genotype-filter-expression','GQ < 20','--genotype-filter-name','LowGQ'];fields=sum((['-F',f] for f in ['CHROM','POS','REF','ALT','FILTER','AC','AN','AF','ID']),[])+sum((['-GF',f] for f in ['GT','DP','GQ']),[])+['-ASGF','AD','-SMA','--show-filtered']
def run(args,java=False,pre=None):return subprocess.run((J if java else [str(E)])+list(map(str,args)),capture_output=True,text=True,timeout=240,preexec_fn=pre,**({} if java else {'env':{'PATH':''}}))
def ok(args,java=False):
 q=run(args,java);assert q.returncode==0,q.stderr;return q
def digest(p):
 with p.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def decoded(p):
 with gzip.open(p,'rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def wf(src,dest,nocall):return ['RustVcfWorkflow','-V',src,'-O',dest,'--sample','A','--sample','C','--show-filtered','--include-id',*gp,'--set-filtered-gt-to-nocall',str(nocall).lower(),*stream]
base=(a.baseline/'workflow.vcf').read_text().splitlines();header='\n'.join(s for s in base if s.startswith('#') and not s.startswith('#CHROM'))+'\n##FILTER=<ID=Ztag,Description="Existing Z">\n##FILTER=<ID=Atag,Description="Existing A">\n'+next(s for s in base if s.startswith('#CHROM'))+'\n';rows=[s.split('\t') for s in base if not s.startswith('#')]
for i,row in enumerate(rows):row[6]=['Ztag;Atag','PASS','.','Atag'][i%4]
text=header+'\n'.join('\t'.join(row) for row in rows)+'\n';cases=[]
def compare(name,src,nocall,measure=False):
 pre=O/(name+'-original-pre.vcf.gz');ok(['VariantFiltration','-V',src,'-O',pre,*flags,*gp],True);ok(['IndexFeatureFile','-I',pre],True)
 direct=O/(name+'-direct.vcf.gz');ok(['VariantFiltration','-V',src,'-O',direct,*flags,*gp,*stream]);assert decoded(pre)==decoded(direct),name
 orig=O/(name+'-original.vcf.gz');ok(['SelectVariants','-V',pre,'-O',orig,'-sn','A','-sn','C','--set-filtered-gt-to-nocall',str(nocall).lower(),*flags],True);ok(['IndexFeatureFile','-I',orig],True);ok(['ValidateVariants','-V',orig,'-Xtype','REF','-Xtype','IDS'],True);table=O/(name+'-original.tsv');ok(['VariantsToTable','-V',orig,'-O',table,*fields],True)
 dest=O/(name+'-workflow');metrics=None
 if measure:
  m=O/(name+'-metrics.json');q=subprocess.run([sys.executable,str(R/'scripts/measure_cli.py'),str(m),str(E),*map(str,wf(src,dest,nocall))],capture_output=True,text=True,timeout=240);assert q.returncode==0,q.stderr;metrics=json.loads(m.read_text())
 else:ok(wf(src,dest,nocall))
 assert decoded(orig)==decoded(dest/'selected.vcf.gz');assert digest(table)==digest(dest/'alleles.tsv');assert {p.name for p in dest.iterdir()}=={'selected.vcf.gz','selected.vcf.gz.tbi','alleles.tsv','run.txt'}
 cases.append({'case':name,'nocall':nocall,'filtered_vcf_sha256':decoded(pre),'final_vcf_sha256':decoded(orig),'tsv_sha256':digest(table),'tsv_bytes':table.stat().st_size,'metrics':metrics});return orig,dest
for ext in ['vcf','vcf.gz']:
 src=O/('small.'+ext);src.write_bytes(bgzf(text.encode(),79) if ext.endswith('gz') else text.encode())
 if ext.endswith('gz'):ok(['IndexFeatureFile','-I',src],True)
 for nocall in [False,True]:compare(ext+str(nocall),src,nocall)
# Large source deliberately repeats differing missing-value/FT/site FILTER cases.
large=O/'large.vcf';h=header.replace('length=100','length=1000000')
with large.open('w') as f:
 f.write(h)
 for i in range(250000):
  row=rows[i%len(rows)].copy();row[1]=str(i+1);row[2]='x'*256+str(i);f.write('\t'.join(row)+'\n')
z=O/'large.vcf.gz'
with large.open('rb') as src,z.open('wb') as out:
 while chunk:=src.read(60000):out.write(block(chunk))
 out.write(block(b''))
ok(['IndexFeatureFile','-I',z],True);orig,dest=compare('large',z,True,True)
with gzip.open(O/'large-original-pre.vcf.gz','rb') as f:pre_size=sum(len(line) for line in f)
with gzip.open(orig,'rb') as f:final_size=sum(len(line) for line in f)
assert pre_size>64*1024*1024 and final_size>64*1024*1024
queries=['chr1:1-4','chr1:124999-125002','chr1:249997-250000']
for region in queries:
 out_hashes=[]
 for tag,src in [('rust',dest/'selected.vcf.gz'),('original',orig)]:
  out=O/(tag+region.replace(':','_')+'.vcf');ok(['SelectVariants','-V',src,'-O',out,'-L',region,*flags],True);out_hashes.append(digest(out))
 assert out_hashes[0]==out_hashes[1]
# Old default still caps output; no-call cannot conceal malformed late values.
old=O/'default-large.vcf';q=run(['VariantFiltration','-V',z,'-O',old,*flags,*gp]);assert q.returncode and '64 MiB' in q.stderr and not old.exists()
late=O/'late.vcf';late.write_bytes(large.read_bytes());row=rows[0].copy();row[1]='250001';row[9]=row[9].replace('40,10,50','40,10')
with late.open('a') as f:f.write('\t'.join(row)+'\n')
out=O/'late-result';q=run(wf(late,out,True));assert q.returncode and not out.exists()
guards=[]
for name,extra in [('site',['--filter-expression','QUAL < 40.0','--filter-name','Low']),('trim',['--remove-unused-alternates','true']),('known',['--known-sites',z])]:
 out=O/(name+'-result');q=run([*wf(O/'small.vcf',out,True),*extra]);assert q.returncode and not out.exists();guards.append([name,q.returncode])
for name,extra in [('isHet',['--genotype-filter-expression','isHet == 1','--genotype-filter-name','Het']),('invert',[*gp,'--invert-genotype-filter-expression','true']),('missing',[*gp,'--missing-values-evaluate-as-failing','true'])]:
 out=O/(name+'.vcf');q=run(['VariantFiltration','-V',O/'small.vcf','-O',out,*flags,*stream,*extra]);assert q.returncode and not out.exists();guards.append([name,q.returncode])
# Damaged terminal BGZF CRC fails the filtration stage without any publication.
raw=(O/'small.vcf.gz').read_bytes();bad=O/'crc.vcf.gz';bad.write_bytes(raw[:-8]+bytes([raw[-8]^1])+raw[-7:]);pathlib.Path(str(bad)+'.tbi').write_bytes(pathlib.Path(str(O/'small.vcf.gz')+'.tbi').read_bytes());out=O/'crc-result';q=run(wf(bad,out,True));assert q.returncode and not out.exists()
race=O/'race';args=wf(O/'small.vcf',race,True)
with concurrent.futures.ThreadPoolExecutor(2) as pool:qs=list(pool.map(lambda _:run(args),range(2)))
assert sorted(q.returncode for q in qs)==[0,2];saved={p.name:digest(p) for p in race.iterdir()};assert run(args).returncode;assert saved=={p.name:digest(p) for p in race.iterdir()}
def limited():
 signal.signal(signal.SIGXFSZ,signal.SIG_IGN);resource.setrlimit(resource.RLIMIT_FSIZE,(4*1024*1024,4*1024*1024))
out=O/'write-error';q=run(wf(z,out,True),pre=limited);assert q.returncode and not out.exists();write_error=q.stderr.strip()
assert not list(O.glob('.gatk-workflow-stage-*')) and not list(O.glob('.gatk-select-stream-*'))
(O/'results.json').write_text(json.dumps({'jar_sha256':sha,'cases':cases,'large_records':250000,'large_filtered_vcf_bytes':pre_size,'large_final_vcf_bytes':final_size,'actual_queries':queries,'default_limit_preserved':True,'late_bad_PL_no_output':True,'guards':guards,'terminal_crc_no_output':True,'concurrent_one_winner':True,'existing_preserved':True,'write_error':write_error,'no_staging_left':True},indent=2)+'\n');print('PASS streamed DP/GQ filtration, no-call and complete original chain >64MiB')
