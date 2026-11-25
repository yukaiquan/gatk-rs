#!/usr/bin/env python3
"""Full-scan interval streaming vs pinned original; synthetic inputs only."""
import argparse,concurrent.futures,gzip,hashlib,json,pathlib,shutil,subprocess,sys
from bam_fixtures import bgzf
R=pathlib.Path(__file__).resolve().parents[1];p=argparse.ArgumentParser();p.add_argument('--out',type=pathlib.Path,required=True);p.add_argument('--large-source',type=pathlib.Path,required=True);a=p.parse_args();O=a.out.resolve();O.mkdir(parents=True);E=R/'target/debug/gatk-rust';jar=R/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar';sha=hashlib.sha256(jar.read_bytes()).hexdigest();assert sha==json.loads((R/'docs/upstream-lock.json').read_text())['local_jar_sha256'];J=['java','-XX:-UsePerfData','-Xmx512m','-jar',str(jar)];flags=['-OVI','false','--add-output-vcf-command-line','false'];stream=['--rust-stream-output','true'];fields=sum((['-F',f] for f in ['CHROM','POS','REF','ALT','FILTER','AC','AN','AF','ID']),[])+sum((['-GF',f] for f in ['GT','DP','GQ']),[])+['-ASGF','AD','-SMA']
def run(args,original=False):return subprocess.run((J if original else [str(E)])+list(map(str,args)),capture_output=True,text=True,timeout=240,**({} if original else {'env':{'PATH':''}}))
def ok(args,original=False):
 q=run(args,original);assert q.returncode==0,q.stderr;return q
def digest(p):
 with p.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def decoded(p):
 with gzip.open(p,'rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def wf(src,dest,regions):return ['RustVcfWorkflow','-V',src,'-O',dest,'--sample','A','--sample','C','--include-id',*stream,*regions]
h='##fileformat=VCFv4.2\n##contig=<ID=chr1,length=100>\n'+''.join(f'##FORMAT=<ID={k},Number={n},Type={t},Description="{k}">\n' for k,n,t in [('GT','1','String'),('AD','R','Integer'),('DP','1','Integer'),('GQ','1','Integer'),('PL','G','Integer')])+'#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tA\tB\tC\n'
rows=[f'chr1\t{pos}\tr{pos}\t{ref}\t{alt}\t30\tPASS\t.\tGT:AD:DP:GQ:PL\t0/1:10,10:20:40:40,0,40\t0/0:20,0:20:40:0,40,80\t0/0:20,0:20:40:0,40,80\n' for pos,ref,alt in [(1,'A','C'),(10,'ACG','A'),(20,'A','G'),(99,'A','C'),(100,'A','G')]]
text=h+''.join(rows);inputs=[]
for ext in ['vcf','vcf.gz']:
 src=O/('input.'+ext);src.write_bytes(bgzf(text.encode(),79) if ext.endswith('gz') else text.encode());ok(['IndexFeatureFile','-I',src],True);inputs.append(src)
bed=O/'include.bed';bed.write_text('chr1\t10\t12\nchr1\t98\t100\n');ex=O/'exclude.bed';ex.write_text('chr1\t99\t100\n');lst=O/'include.interval_list';lst.write_text('@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:100\nchr1\t11\t12\t+\tone\nchr1\t99\t100\t+\ttwo\n')
profiles=[('ends',['-L','chr1:1-1','-L','chr1:99-100','-L','chr1:100-100']),('subtract',['-L','chr1:1-100','-XL','chr1:20-99']),('empty',['-L','chr1:40-50']),('bed',['-L',bed,'-XL',ex]),('list',['-L',lst,'-XL','chr1:100-100']),('exclude-only',['-XL','chr1:2-99'])]
cases=[]
for src in inputs:
 for name,regions in profiles:
  key=src.name+'-'+name;dest=O/(key+'-workflow');ok(wf(src,dest,regions));orig=O/(key+'-original.vcf');ok(['SelectVariants','-V',src,'-O',orig,'-sn','A','-sn','C',*flags,*regions],True);assert hashlib.sha256(orig.read_bytes()).hexdigest()==decoded(dest/'selected.vcf.gz'),key
  table=O/(key+'-original.tsv');ok(['VariantsToTable','-V',orig,'-O',table,*fields],True);assert digest(table)==digest(dest/'alleles.tsv'),key
  direct=O/(key+'-direct.vcf');ok(['SelectVariants','-V',src,'-O',direct,'-sn','A','-sn','C',*flags,*regions,*stream]);assert direct.read_bytes()==orig.read_bytes()
  cases.append({'case':key,'data_rows':sum(not s.startswith('#') for s in orig.read_text().splitlines()),'complete_vcf_sha256':digest(orig),'complete_tsv_sha256':digest(table)})
# Large indexed BGZF: exclude a middle range but retain most records and >64 MiB output.
src=a.large_source.resolve();regions=['-L','chr1:1-250000','-XL','chr1:100-200'];dest=O/'large-workflow';metrics=O/'metrics.json';q=subprocess.run([sys.executable,str(R/'scripts/measure_cli.py'),str(metrics),str(E),*map(str,wf(src,dest,regions))],capture_output=True,text=True,timeout=240);assert q.returncode==0,q.stderr
orig=O/'large-original.vcf.gz';ok(['SelectVariants','-V',src,'-O',orig,'-sn','A','-sn','C',*flags,*regions],True);ok(['IndexFeatureFile','-I',orig],True);table=O/'large-original.tsv';ok(['VariantsToTable','-V',orig,'-O',table,*fields],True);assert decoded(orig)==decoded(dest/'selected.vcf.gz');assert digest(table)==digest(dest/'alleles.tsv')
queries=['chr1:1-2','chr1:99-201','chr1:249999-250000']
for region in queries:
 results=[]
 for tag,v in [('rust',dest/'selected.vcf.gz'),('original',orig)]:
  out=O/(tag+region.replace(':','_')+'.vcf');ok(['SelectVariants','-V',v,'-O',out,'-L',region,*flags],True);results.append(digest(out))
 assert results[0]==results[1]
# Late invalid genotype is outside the retained interval, but must still be checked.
bad=O/'bad-outside.vcf.gz';bad.write_bytes(bgzf((text+rows[-1].replace('0/0:20,0:20:40:0,40,80','0/9:20,0:20:40:0,40,80')).encode(),79));shutil.copyfile(str(inputs[1])+'.tbi',str(bad)+'.tbi');guards=[]
for mode in ['select','workflow']:
 out=O/('bad-'+mode+('.vcf' if mode=='select' else '-result'));args=wf(bad,out,['-L','chr1:1-1']) if mode=='workflow' else ['SelectVariants','-V',bad,'-O',out,'-sn','A','-sn','C',*flags,*stream,'-L','chr1:1-1'];q=run(args);assert q.returncode and 'GT indices' in q.stderr and not out.exists(),q.stderr;guards.append([mode,'outside-bad-GT',q.returncode])
for name,regions in [('unknown',['-L','missing:1-2']),('beyond',['-L','chr1:99-101']),('trim-filter',['-L','chr1','--remove-unused-alternates','true','--filter-expression','DP < 10','--filter-name','Low']),('padding',['-L','chr1','-ip','1'])]:
 out=O/(name+'-result');q=run(wf(inputs[1],out,regions));assert q.returncode and not out.exists();guards.append([name,q.returncode])
# Same-source and existing output protection; aliases map to the same exclusion logic.
saved=digest(inputs[1]);q=run(['SelectVariants','-V',inputs[1],'-O',inputs[1],'-sn','A',*flags,*stream,'-L','chr1']);assert q.returncode and digest(inputs[1])==saved
race=O/'race';args=wf(inputs[1],race,['--interval','chr1','--exclude-interval','chr1:20-99'])
with concurrent.futures.ThreadPoolExecutor(2) as pool:rs=list(pool.map(lambda _:run(args),range(2)))
assert sorted(q.returncode for q in rs)==[0,2];assert (race/'alleles.tsv').read_bytes()==(O/'input.vcf.gz-subtract-workflow/alleles.tsv').read_bytes();saved={p.name:digest(p) for p in race.iterdir()};assert run(args).returncode;assert saved=={p.name:digest(p) for p in race.iterdir()}
assert not list(O.glob('.gatk-workflow-stage-*')) and not list(O.glob('.gatk-select-stream-*'))
with gzip.open(orig,'rb') as f:
 decoded_bytes=0;record_count=0
 for line in f:decoded_bytes+=len(line);record_count+=not line.startswith(b'#')
assert record_count==249899
(O/'results.json').write_text(json.dumps({'jar_sha256':sha,'small_cases':cases,'large':{'input_sha256':digest(src),'selected_records':record_count,'decoded_vcf_bytes':decoded_bytes,'vcf_sha256':decoded(orig),'tsv_bytes':table.stat().st_size,'tsv_sha256':digest(table),'measurements':json.loads(metrics.read_text()),'queries':queries},'guards':guards,'same_source_and_existing_preserved':True,'concurrent_one_complete_winner':True,'no_staging_left':True},indent=2)+'\n');print('PASS streamed interval workflow and SelectVariants: 12 small, large original, queries and protection')
