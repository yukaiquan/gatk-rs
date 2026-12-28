#!/usr/bin/env python3
"""Synthetic anchored short-indel subset/workflow vs pinned original CLI."""
import argparse,concurrent.futures,gzip,hashlib,json,pathlib,subprocess
from lifted_limit import same_as_gatk
from bam_fixtures import bgzf
R=pathlib.Path(__file__).resolve().parents[1];p=argparse.ArgumentParser();p.add_argument('--out',type=pathlib.Path,required=True);p.add_argument('--probe',action='store_true');a=p.parse_args();O=a.out.resolve();O.mkdir(parents=True,exist_ok=False)
E=R/'target/debug/gatkrs';jar=R/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar';digest=hashlib.sha256(jar.read_bytes()).hexdigest();assert digest==json.loads((R/'docs/upstream-lock.json').read_text())['local_jar_sha256'];J=['java','-XX:-UsePerfData','-Xmx256m','-jar',str(jar)]
def call(e,args):return subprocess.run((J if e=='original' else [str(E)])+list(map(str,args)),capture_output=True,text=True,timeout=120,**({} if e=='original' else {'env':{'PATH':''}}))
def ok(e,args):
 q=call(e,args);assert q.returncode==0,(e,args,q.stderr);return q
flags=['-OVI','false','--add-output-vcf-command-line','false'];h='##fileformat=VCFv4.2\n##contig=<ID=chr1,length=200>\n##FILTER=<ID=Old,Description="Old">\n'+''.join(f'##INFO=<ID={k},Number={n},Type={t},Description="{k}">\n' for k,n,t in [('AC','A','Integer'),('AN','1','Integer'),('AF','A','Float'),('DP','1','Integer')])+''.join(f'##FORMAT=<ID={k},Number={n},Type={t},Description="{k}">\n' for k,n,t in [('GT','1','String'),('AD','R','Integer'),('DP','1','Integer'),('GQ','1','Integer'),('PL','G','Integer'),('FT','1','String')])+'#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tA\tB\tC\n'
# Include insertions/deletions, repeated bases and the maximum supported length.
events=[(10,'A','AT'),(20,'AC','A'),(30,'A','C'),(40,'A','AGCT'),(50,'ACGT','A'),(70,'A','AA'),(80,'AA','A'),(100,'A','A'+'C'*20),(130,'A'+'C'*20,'A')]
seq=list('A'*200)
for pos,ref,alt in events:seq[pos-1:pos-1+len(ref)]=ref
ref=O/'ref.fa';ref.write_text('>chr1\n'+''.join(seq)+'\n');(O/'ref.fa.fai').write_text('chr1\t200\t6\t200\t201\n');(O/'ref.dict').write_text('@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:200\n')
rows=[]
for i,(pos,r,alt) in enumerate(events):
 aa=['0/1:8,4:12:30:30,0,60:PASS','0|1:8,4:12:30:30,0,60:Low','./.:.:.:.:.:.','0/.:2,0:2:10:5,5,5:PASS'][i%4]
 rows.append(f'chr1\t{pos}\t.\t{r}\t{alt}\t30\t'+('Old' if i==3 else '.')+'\tAC=3;AN=6;AF=0.500;DP=40\tGT:AD:DP:GQ:PL:FT\t'+aa+'\t0/0:16,0:16:40:0,40,80:PASS\t1/1:0,12:12:40:80,40,0:PASS\n')
s=O/'input.vcf';s.write_text(h+''.join(rows));z=O/'input.vcf.gz';z.write_bytes(bgzf(s.read_bytes(),97));ok('original',['IndexFeatureFile','-I',s]);ok('original',['IndexFeatureFile','-I',z])
if a.probe:
 out=O/'original.vcf';ok('original',['SelectVariants','-V',s,'-O',out,'-sn','C','-sn','A',*flags]);q=call('rust',['RustVcfWorkflow','-V',s,'-O',O/'rust','--sample','A','--sample','C']);assert q.returncode!=0;(O/'probe.json').write_text(json.dumps({'original_select_exit':0,'rust_exit':q.returncode,'stderr':q.stderr},indent=2));print(q.stderr);raise SystemExit
fields=sum((['-F',x] for x in ['CHROM','POS','REF','ALT','FILTER','AC','AN','AF']),[])+sum((['-GF',x] for x in ['GT','DP','GQ']),[])+['-ASGF','AD','-SMA','--show-filtered']
profiles=[('whole',[],[]),('overlap',['chr1:21-22','chr1:20-31','chr1:140-141'],[]),('filtered',[],['--filter-expression','QUAL < 40.0','--filter-name','LowQual'])]
def compare(job):
 mode,profile=job;name,regions,site=profile;source=s if mode=='plain' else z;d=O/(mode+'-'+name);d.mkdir();sel=d/'original.selected.vcf.gz';final=d/'original.vcf.gz';table=d/'original.tsv';iv=sum((['-L',r] for r in regions),[])
 ok('original',['SelectVariants','-V',source,'-O',sel,'-sn','C','-sn','A',*iv,*flags]);ok('original',['IndexFeatureFile','-I',sel])
 if site:ok('original',['VariantFiltration','-V',sel,'-O',final,*site,*flags])
 else:final.write_bytes(sel.read_bytes())
 ok('original',['IndexFeatureFile','-I',final]);ok('original',['ValidateVariants','-V',final,'-R',ref]);ok('original',['VariantsToTable','-V',final,'-O',table,*fields])
 out=d/'result';args=['RustVcfWorkflow','-V',source,'-O',out,'--sample','C','--sample','A','--reference',ref,'--show-filtered',*sum((['--interval',r] for r in regions),[]),*site];ok('rust',args)
 assert gzip.decompress(final.read_bytes())==gzip.decompress((out/'selected.vcf.gz').read_bytes()),d
 assert table.read_bytes()==(out/'alleles.tsv').read_bytes(),d
 ok('original',['ValidateVariants','-V',out/'selected.vcf.gz','-R',ref])
 before={f.name:hashlib.sha256(f.read_bytes()).hexdigest() for f in out.iterdir()};assert call('rust',args).returncode!=0;assert before=={f.name:hashlib.sha256(f.read_bytes()).hexdigest() for f in out.iterdir()}
 return {'case':mode+'-'+name,'complete_vcf_tsv_exact':True,'original_reads_rust_index':True,'existing_preserved':True,'vcf':gzip.decompress(final.read_bytes()).decode(),'tsv':table.read_text()}
with concurrent.futures.ThreadPoolExecutor(3) as pool:results=list(pool.map(compare,[(m,p) for m in ['plain','bgzf'] for p in profiles]))
subsets=[]
for name,extra in [('nocall',['--set-filtered-gt-to-nocall','true']),('original-counts',['--keep-original-ac','true','--keep-original-dp','true'])]:
 outs=[]
 for e in ['original','rust']:
  out=O/(e+'-'+name+'.vcf');ok(e,['SelectVariants','-V',s,'-O',out,'-sn','A','-sn','C',*extra,*flags]);outs.append(out.read_text())
 assert outs[0]==outs[1],name;subsets.append({'case':name,'complete_vcf_exact':True})
guards=[]
def workflow_as_gatk(source,out):
 selected=out/'selected.vcf.gz';return same_as_gatk(jar,['','SelectVariants','-V',source,'-O',selected,'-sn','A','-sn','C',*flags],selected)
for name,r,alt,extra in [('long','A','A'+'C'*21,[]),('complex','AC','ATG',[]),('two-alt','A','AT,C',[]),('symbolic','A','<DEL>',[]),('star','A','*',[]),('unused-overlong','A','A'+'C'*21,['--remove-unused-alternates','true'])]:
 f=O/(name+'.vcf');f.write_text(s.read_text()+f'chr1\t180\t.\t{r}\t{alt}\t30\t.\tAC=3;AN=6;AF=0.500;DP=40\tGT:AD:DP:GQ:PL:FT\t0/1:1,1:2:20:20,0,20:PASS\t0/0:2,0:2:20:0,20,40:PASS\t1/1:0,2:2:20:40,20,0:PASS\n')
 for old in [False,True]:
  out=O/(name+str(old)+'.vcf')
  if old:out.write_text('previous')
  q=call('rust',['SelectVariants','-V',f,'-O',out,'-sn','A','-sn','C',*extra,*flags]);assert same_as_gatk(jar,q.args,out) if q.returncode==0 else (out.read_text()=='previous' if old else not out.exists());guards.append({'case':name,'existing':old,'exit':q.returncode})
 if not extra:
  out=O/(name+'-workflow');q=call('rust',['RustVcfWorkflow','-V',f,'-O',out,'--sample','A','--sample','C']);assert workflow_as_gatk(f,out) if q.returncode==0 else not out.exists();assert not list(O.glob('.gatk-workflow-stage-*'));guards.append({'case':name+'-workflow','exit':q.returncode})
# Genotype filters accept indels of any length.
out=O/'genotype-long';q=call('rust',['RustVcfWorkflow','-V',O/'long.vcf','-O',out,'--sample','A','--sample','C','--genotype-filter-expression','DP < 10','--genotype-filter-name','Low']);assert q.returncode==0 and out.exists() and not list(O.glob('.gatk-workflow-stage-*'));guards.append({'case':'genotype-overlong-indel','exit':q.returncode})
races=[]
for i in range(3):
 out=O/('race-'+str(i));args=['RustVcfWorkflow','-V',z,'-O',out,'--sample','C','--sample','A','--reference',ref,'--show-filtered']
 with concurrent.futures.ThreadPoolExecutor(2) as pool:qs=list(pool.map(lambda _:call('rust',args),range(2)))
 assert sorted(q.returncode for q in qs)==[0,2] and not list(O.glob('.gatk-workflow-stage-*'))
 expected=next(x for x in results if x['case']=='bgzf-whole');assert gzip.decompress((out/'selected.vcf.gz').read_bytes()).decode()==expected['vcf'];assert (out/'alleles.tsv').read_text()==expected['tsv'];races.append({'case':i,'one_winner_complete':True})
# A late syntactically valid REF mismatch must fail the mandatory validator.
bad=O/'ref-mismatch.vcf';bad.write_text(s.read_text().replace('chr1\t130\t.\tA'+'C'*20,'chr1\t130\t.\tA'+'G'*20))
out=O/'ref-mismatch-result';q=call('rust',['RustVcfWorkflow','-V',bad,'-O',out,'--sample','A','--sample','C','--reference',ref]);assert q.returncode!=0 and 'ValidateVariants' in q.stderr and not out.exists() and not list(O.glob('.gatk-workflow-stage-*'));guards.append({'case':'late-ref-mismatch','exit':q.returncode})
(O/'results.json').write_text(json.dumps({'jar_sha256':digest,'events':events,'workflows':results,'subsets':subsets,'guards':guards,'races':races},indent=2)+'\n');print('PASS',len(results),'workflows;',len(subsets),'subsets;',len(guards),'guards;',len(races),'races')
