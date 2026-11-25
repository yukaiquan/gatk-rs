#!/usr/bin/env python3
"""Independent sample-column width acceptance, using only synthetic low loci."""
import argparse,gzip,hashlib,json,pathlib,subprocess
R=pathlib.Path(__file__).resolve().parents[1];p=argparse.ArgumentParser();p.add_argument('--out',type=pathlib.Path,required=True);p.add_argument('--capture-old',action='store_true');p.add_argument('--old-baseline',type=pathlib.Path);a=p.parse_args();O=a.out.resolve();O.mkdir(parents=True,exist_ok=True);E=R/'target/debug/gatk-rust';jar=R/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar';J=['java','-XX:-UsePerfData','-Xmx512m','-jar',str(jar)];flags=['-OVI','false','--add-output-vcf-command-line','false'];stream=['--rust-stream-output','true'];fields=sum((['-F',f] for f in ['CHROM','POS','REF','ALT','FILTER','AC','AN','AF','ID']),[])+sum((['-GF',f] for f in ['GT','DP','GQ']),[])+['-ASGF','AD','-SMA'];wide=sum((['-F',f] for f in ['CHROM','POS','ID','REF','ALT']),[])+sum((['-GF',f] for f in ['GT','AD','DP','GQ','PL']),[])
def run(args,original=False):return subprocess.run((J if original else [str(E)])+list(map(str,args)),capture_output=True,text=True,timeout=120,**({} if original else {'env':{'PATH':''}}))
def ok(args,original=False):
 q=run(args,original);assert q.returncode==0,q.stderr;return q
def digest(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def fixture(n):
 path=O/f'input-{n}.vcf'
 if path.exists():return path
 h='##fileformat=VCFv4.2\n##contig=<ID=chr1,length=1000>\n'+''.join(f'##INFO=<ID={k},Number={num},Type={t},Description="{k}">\n' for k,num,t in [('AC','A','Integer'),('AN','1','Integer'),('AF','A','Float'),('DP','1','Integer')])+''.join(f'##FORMAT=<ID={k},Number={num},Type={t},Description="{k}">\n' for k,num,t in [('GT','1','String'),('AD','R','Integer'),('DP','1','Integer'),('GQ','1','Integer'),('PL','G','Integer')])+'#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t'+'\t'.join(f'S{i:04d}' for i in reversed(range(n)))+'\n'
 rows=[]
 for site in range(3):
  calls=[]
  for i in reversed(range(n)):
   if i==n-1:calls.append('0|1:7,13:20:37:37,0,61')
   elif (i+site)%11==0:calls.append('./.:.:.:.:.')
   elif (i+site)%3==0:calls.append('0|1:7,13:20:37:37,0,61')
   else:calls.append('0/0:17,0:17:45:0,45,90')
  rows.append(f'chr1\t{10+site*10}\trs{site}\tA\tC\t30\tPASS\tDP=99\tGT:AD:DP:GQ:PL\t'+'\t'.join(calls)+'\n')
 path.write_text(h+''.join(rows));return path
def wf(n,dest,extra=()):return ['RustVcfWorkflow','-V',fixture(n),'-O',dest,'--sample','S0000','--sample',f'S{n-1:04d}',*extra]
if a.capture_old:
 results=[]
 for n in [128,129,666]:
  for mode,args,dest in [('workflow',wf(n,O/f'old-workflow-{n}',stream),O/f'old-workflow-{n}'),('wide-table',['VariantsToTable','-V',fixture(n),'-O',O/f'old-wide-{n}.tsv',*wide,*stream],O/f'old-wide-{n}.tsv')]:
   q=run(args);assert (q.returncode==0)==(n==128);assert dest.exists()==(n==128);results.append({'samples':n,'mode':mode,'exit':q.returncode,'stderr':q.stderr})
 (O/'old.json').write_text(json.dumps(results,indent=2)+'\n');print('PASS recorded old 128 accepted / 129 and 666 rejected');raise SystemExit
sha=hashlib.sha256(jar.read_bytes()).hexdigest();assert sha==json.loads((R/'docs/upstream-lock.json').read_text())['local_jar_sha256'];old=json.loads(a.old_baseline.read_text())['old_behavior'] if a.old_baseline else json.loads((O/'old.json').read_text());cases=[]
for n in [128,129,666,1024]:
 src=fixture(n);dest=O/f'workflow-{n}';ok(wf(n,dest,[*stream,'--include-id']))
 original=O/f'original-{n}.vcf.gz';ok(['SelectVariants','-V',src,'-O',original,'-sn',f'S{n-1:04d}','-sn','S0000',*flags],True);ok(['IndexFeatureFile','-I',original],True)
 assert gzip.decompress(original.read_bytes())==gzip.decompress((dest/'selected.vcf.gz').read_bytes())
 narrow=O/f'original-{n}.tsv';ok(['VariantsToTable','-V',original,'-O',narrow,*fields],True);assert narrow.read_bytes()==(dest/'alleles.tsv').read_bytes()
 for region in ['chr1:10-10','chr1:20-30']:
  qs=[]
  for tag,inp in [('rust',dest/'selected.vcf.gz'),('original',original)]:
   out=O/f'query-{n}-{tag}-{region.replace(":","_")}.vcf';ok(['SelectVariants','-V',inp,'-O',out,'-L',region,*flags],True);qs.append(out.read_bytes())
  assert qs[0]==qs[1]
 rust=O/f'wide-{n}.tsv';java=O/f'wide-original-{n}.tsv';ok(['VariantsToTable','-V',src,'-O',rust,*wide,*stream]);ok(['VariantsToTable','-V',src,'-O',java,*wide],True);assert rust.read_bytes()==java.read_bytes()
 # Explicit false keeps the existing subset limit; table default never had a sample cap.
 q=run(wf(n,O/f'default-{n}',['--rust-stream-output','false']));assert (q.returncode==0)==(n==128)
 plain=O/f'wide-default-{n}.tsv';ok(['VariantsToTable','-V',src,'-O',plain,*wide]);assert plain.read_bytes()==java.read_bytes()
 cases.append({'samples':n,'input_sha256':digest(src),'vcf_sha256':hashlib.sha256(gzip.decompress(original.read_bytes())).hexdigest(),'projected_table_sha256':digest(narrow),'unprojected_columns':len(rust.read_text().splitlines()[0].split('\t')),'unprojected_table_bytes':rust.stat().st_size,'unprojected_table_sha256':digest(rust),'real_index_queries':2})
# Width limit, duplicates, column counts, and late invalid GT in an unselected column.
src=fixture(666);lines=src.read_text().splitlines();header=next(i for i,s in enumerate(lines) if s.startswith('#CHROM'));variants={}
x=lines.copy();c=x[header].split('\t');c[10]=c[9];x[header]='\t'.join(c);variants['duplicate']='\n'.join(x)+'\n'
x=lines.copy();x[-1]='\t'.join(x[-1].split('\t')[:-1]);variants['short-last']='\n'.join(x)+'\n'
x=lines.copy();x[-1]+='\t0/0';variants['extra-last']='\n'.join(x)+'\n'
x=lines.copy();c=x[-1].split('\t');c[100]='9/9:7,13:20:37:37,0,61';x[-1]='\t'.join(c);variants['bad-unselected-last']='\n'.join(x)+'\n'
guards=[]
for name,text in variants.items():
 path=O/(name+'.vcf');path.write_text(text)
 for mode in ['workflow','table']:
  out=O/(name+('-dir' if mode=='workflow' else '.tsv'));args=['RustVcfWorkflow','-V',path,'-O',out,'--sample','S0000','--sample','S0665',*stream] if mode=='workflow' else ['VariantsToTable','-V',path,'-O',out,*wide,*stream];q=run(args);assert q.returncode!=0 and not out.exists(),(name,mode,q.stderr);guards.append([name,mode,q.returncode])
for mode in ['workflow','table']:
 path=fixture(1025);out=O/('overlimit-dir' if mode=='workflow' else 'overlimit.tsv');args=wf(1025,out,stream) if mode=='workflow' else ['VariantsToTable','-V',path,'-O',out,*wide,*stream];q=run(args);assert q.returncode!=0 and not out.exists();guards.append(['overlimit',mode,q.returncode])
# Existing and arriving files are governed by the unchanged staged publication.
out=O/'workflow-666';saved={p.name:digest(p) for p in out.iterdir()};assert run(wf(666,out,stream)).returncode!=0;assert saved=={p.name:digest(p) for p in out.iterdir()}
out=O/'wide-666.tsv';saved=digest(out);assert run(['VariantsToTable','-V',src,'-O',out,*wide,*stream]).returncode!=0;assert digest(out)==saved
assert not list(O.glob('.gatk-workflow-stage-*')) and not list(O.glob('.gatk-select-stream-*'))
(O/'results.json').write_text(json.dumps({'jar_sha256':sha,'old_behavior':old,'cases':cases,'guards':guards,'default_behavior_preserved':True,'existing_outputs_preserved':True,'no_staging_left':True},indent=2)+'\n');print('PASS sample width: complete workflow and independent wide tables')
