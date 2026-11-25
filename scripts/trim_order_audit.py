#!/usr/bin/env python3
"""Coordinate reorder and equal-start original behavior."""
import argparse,concurrent.futures,gzip,hashlib,json,pathlib,subprocess
from bam_fixtures import bgzf
R=pathlib.Path(__file__).resolve().parents[1];p=argparse.ArgumentParser();p.add_argument('--out',type=pathlib.Path,required=True);p.add_argument('--probe',action='store_true');a=p.parse_args();O=a.out.resolve();O.mkdir(parents=True,exist_ok=False);E=R/'target/debug/gatk-rust';jar=R/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar';sha=hashlib.sha256(jar.read_bytes()).hexdigest();assert sha==json.loads((R/'docs/upstream-lock.json').read_text())['local_jar_sha256'];J=['java','-XX:-UsePerfData','-Xmx256m','-jar',str(jar)]
def call(e,args):return subprocess.run((J if e=='original' else [str(E)])+list(map(str,args)),capture_output=True,text=True,timeout=120,**({} if e=='original' else {'env':{'PATH':''}}))
def ok(e,args):
 q=call(e,args);assert q.returncode==0,(e,args,q.stderr);return q
flags=['-OVI','false','--add-output-vcf-command-line','false'];h='##fileformat=VCFv4.2\n##contig=<ID=chr2,length=2000>\n##contig=<ID=chr1,length=2000>\n'+''.join(f'##INFO=<ID={k},Number={n},Type={t},Description="{k}">\n' for k,n,t in [('AC','A','Integer'),('AN','1','Integer'),('AF','A','Float'),('DP','1','Integer')])+''.join(f'##FORMAT=<ID={k},Number={n},Type={t},Description="{k}">\n' for k,n,t in [('GT','1','String'),('AD','R','Integer'),('DP','1','Integer'),('GQ','1','Integer'),('PL','G','Integer'),('FT','1','String')])+'#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tA\tB\tC\n'
def row(chrom,pos,id,ref,alt):return f'{chrom}\t{pos}\t{id}\t{ref}\t{alt}\t30\tPASS\tAC=1,1;AN=6;AF=0.167,0.167;DP=60\tGT:AD:DP:GQ:PL:FT\t0/2:8,3,9:20:37:60,40,20,30,10,0:PASS\t0/0:20,0,0:20:40:0,20,40,60,80,100:PASS\t0/0:20,0,0:20:40:0,20,40,60,80,100:PASS\n'
profiles={}
for count in [2,3,4,8]:
 rows=[row('chr2',1,'shift','ACGT','A,ACGA')]+[row('chr2',4,'tie'+str(i),'T','A,C') for i in range(count-1)]+[row('chr1',1,'other','A','C,G')];profiles['ties'+str(count)]=rows
profiles['cross']=[row('chr2',1,'shift','ACGT','A,ACGA'),row('chr2',2,'before','C','G,T'),row('chr2',5,'after','A','C,G'),row('chr1',1,'other','A','C,G')]
profiles['far']=profiles['ties4'][:-1]+[row('chr2',1500,'far','A','C,G')]+profiles['ties4'][-1:]
def probe(item):
 name,rows=item;source=O/(name+'.vcf');source.write_text(h+''.join(rows));out=O/(name+'.original.vcf');ok('original',['SelectVariants','-V',source,'-O',out,'-sn','A','-sn','C','--remove-unused-alternates','true',*flags]);return {'case':name,'original':out.read_text(),'ids':[x.split('\t')[2] for x in out.read_text().splitlines() if not x.startswith('#')]}
with concurrent.futures.ThreadPoolExecutor(3) as pool:results=list(pool.map(probe,profiles.items()))
(O/'results.json').write_text(json.dumps({'jar_sha256':sha,'cases':results},indent=2)+'\n');print([(x['case'],x['ids']) for x in results],flush=True)
if a.probe:raise SystemExit
# Full compressed CLI output and native-index Tabix queries, not only ID order.
verified=[]
for c in results:
 name=c['case'];source=O/(name+'.vcf');out=O/(name+'.rust.vcf.gz');ok('rust',['SelectVariants','-V',source,'-O',out,'-sn','A','-sn','C','--remove-unused-alternates','true',*flags]);assert gzip.decompress(out.read_bytes()).decode()==c['original'];ok('rust',['IndexFeatureFile','-I',out])
 oz=O/(name+'.original.vcf.gz');oz.write_bytes(bgzf(c['original'].encode(),79));ok('original',['IndexFeatureFile','-I',oz])
 for region in ['chr2:2-4','chr1:1-1']:
  qs=[]
  for tag,path in [('rust',out),('original',oz)]:
   dest=O/(name+'-'+tag+'-'+region.replace(':','_')+'.query.vcf');ok('original',['SelectVariants','-V',path,'-O',dest,'-L',region,*flags]);qs.append(dest.read_text())
  assert qs[0]==qs[1],(name,region)
 verified.append({'case':name,'complete_vcf_exact':True,'tabix_queries_exact':2})
ref=O/'ref.fa';seq2='ACGT'+'A'*1996;seq1='A'*2000;ref.write_text('>chr2\n'+seq2+'\n>chr1\n'+seq1+'\n');(O/'ref.fa.fai').write_text('chr2\t2000\t6\t2000\t2001\nchr1\t2000\t2013\t2000\t2001\n');(O/'ref.dict').write_text('@HD\tVN:1.6\n@SQ\tSN:chr2\tLN:2000\n@SQ\tSN:chr1\tLN:2000\n')
fields=sum((['-F',x] for x in ['CHROM','POS','REF','ALT','FILTER','AC','AN','AF']),[])+sum((['-GF',x] for x in ['GT','DP','GQ']),[])+['-ASGF','AD','-SMA','--show-filtered'];workflows=[]
for name in ['cross','ties8','far']:
 source=O/(name+'.vcf.gz');source.write_bytes(bgzf((O/(name+'.vcf')).read_bytes(),79));ok('original',['IndexFeatureFile','-I',source]);expected=O/(name+'.original.vcf.gz');table=O/(name+'.original.tsv');ok('original',['ValidateVariants','-V',expected,'-R',ref]);ok('original',['VariantsToTable','-V',expected,'-O',table,*fields]);out=O/(name+'-result');args=['RustVcfWorkflow','-V',source,'-O',out,'--sample','C','--sample','A','--reference',ref,'--remove-unused-alternates','true','--show-filtered'];ok('rust',args);assert gzip.decompress((out/'selected.vcf.gz').read_bytes())==gzip.decompress(expected.read_bytes());assert (out/'alleles.tsv').read_bytes()==table.read_bytes();ok('original',['ValidateVariants','-V',out/'selected.vcf.gz','-R',ref]);before={f.name:hashlib.sha256(f.read_bytes()).hexdigest() for f in out.iterdir()};assert call('rust',args).returncode!=0;assert before=={f.name:hashlib.sha256(f.read_bytes()).hexdigest() for f in out.iterdir()};workflows.append({'case':name,'complete_vcf_tsv_exact':True,'existing_preserved':True})
guards=[];base=(O/'cross.vcf').read_text();rs=profiles['cross']
badcases={'missing-dictionary':base.replace('##contig=<ID=chr2,length=2000>\n',''),'dictionary-order':base.replace('##contig=<ID=chr2,length=2000>\n##contig=<ID=chr1,length=2000>','##contig=<ID=chr1,length=2000>\n##contig=<ID=chr2,length=2000>'),'input-order':h+rs[1]+rs[0]+''.join(rs[2:]),'reentered-contig':base+row('chr2',6,'late','A','C,G'),'late-bad-PL':base+row('chr1',6,'bad','A','C,G').replace('60,40,20,30,10,0','60,40')}
for name,text in badcases.items():
 f=O/(name+'.vcf');f.write_text(text)
 for old in [False,True]:
  out=O/(name+str(old)+'.out.vcf')
  if old:out.write_text('previous')
  q=call('rust',['SelectVariants','-V',f,'-O',out,'-sn','A','-sn','C','--remove-unused-alternates','true',*flags]);assert q.returncode!=0 and (out.read_text()=='previous' if old else not out.exists());guards.append({'case':name,'existing':old,'exit':q.returncode})
 out=O/(name+'-result');q=call('rust',['RustVcfWorkflow','-V',f,'-O',out,'--sample','A','--sample','C','--remove-unused-alternates','true']);assert q.returncode!=0 and not out.exists() and not list(O.glob('.gatk-workflow-stage-*'));guards.append({'case':name+'-workflow','exit':q.returncode})
# Resource boundary is a Rust budget test, not a claim of original large-input equivalence.
budgets=[]
for count in [100000,100001]:
 f=O/('budget'+str(count)+'.vcf');f.write_text(h+row('chr2',1,'shift','ACGT','A,ACGA')+row('chr2',4,'tie','T','A,C')*(count-1));out=O/('budget'+str(count)+'.out.vcf');q=call('rust',['SelectVariants','-V',f,'-O',out,'-sn','A','-sn','C','--remove-unused-alternates','true',*flags]);assert (q.returncode==0)==(count==100000)
 if count==100000:assert sum(not x.startswith('#') for x in out.read_text().splitlines())==count
 else:assert not out.exists() and '100000' in q.stderr
 budgets.append({'records':count,'exit':q.returncode})
races=[]
for i in range(3):
 out=O/('race-'+str(i));args=['RustVcfWorkflow','-V',O/'cross.vcf.gz','-O',out,'--sample','A','--sample','C','--reference',ref,'--show-filtered','--remove-unused-alternates','true']
 with concurrent.futures.ThreadPoolExecutor(2) as pool:qs=list(pool.map(lambda _:call('rust',args),range(2)))
 assert sorted(q.returncode for q in qs)==[0,2] and not list(O.glob('.gatk-workflow-stage-*'));assert gzip.decompress((out/'selected.vcf.gz').read_bytes())==gzip.decompress((O/'cross.original.vcf.gz').read_bytes());assert (out/'alleles.tsv').read_bytes()==(O/'cross.original.tsv').read_bytes();races.append({'one_winner_complete':True})
(O/'results.json').write_text(json.dumps({'jar_sha256':sha,'original':results,'comparisons':verified,'workflows':workflows,'guards':guards,'budgets':budgets,'races':races},indent=2)+'\n');print('PASS',len(verified),'VCF;',len(workflows),'workflows;',len(guards),'guards;',len(races),'races')
