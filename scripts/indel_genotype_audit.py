#!/usr/bin/env python3
"""Short-indel FT/no-call and native workflow, pinned complete-output differential."""
import argparse,concurrent.futures,gzip,hashlib,json,pathlib,subprocess
from bam_fixtures import bgzf
from lifted_limit import same_as_gatk
R=pathlib.Path(__file__).resolve().parents[1];p=argparse.ArgumentParser();p.add_argument('--out',type=pathlib.Path,required=True);a=p.parse_args();O=a.out.resolve();O.mkdir(parents=True,exist_ok=False);E=R/'target/debug/gatkrs';jar=R/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar';digest=hashlib.sha256(jar.read_bytes()).hexdigest();assert digest==json.loads((R/'docs/upstream-lock.json').read_text())['local_jar_sha256'];J=['java','-XX:-UsePerfData','-Xmx256m','-jar',str(jar)]
def call(engine,args):return subprocess.run((J if engine=='original' else [str(E)])+list(map(str,args)),capture_output=True,text=True,timeout=120,**({} if engine=='original' else {'env':{'PATH':''}}))
def ok(engine,args):
 q=call(engine,args);assert q.returncode==0,(engine,args,q.stderr);return q
h='##fileformat=VCFv4.2\n##contig=<ID=chr1,length=300>\n'+''.join(f'##FORMAT=<ID={k},Number={n},Type={t},Description="{k}">\n' for k,n,t in [('GT','1','String'),('AD','R','Integer'),('DP','1','Integer'),('GQ','1','Integer'),('PL','G','Integer'),('FT','1','String')])+'#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tA\tB\tC\n'
rows=[('0/1:3,2:5:10:40,10,50:Old','0/0:20,0:20:40:0,40,80:PASS','1/1:.:.:.:.:.'),('0/.:1,0:.:.:1,1,1:.','./.:0,0:0:0:3,3,3:Old','0|1:5,5:10:20:20,0,20:.'),('0/1:.:20:40:.:Old','0/0:.:20:40:.:PASS','0/0:.:20:40:.:.'),('./1:2,3:5:10:7,8,9:.','./.:.:.:.:.:.','0/0')]
rows += [rows[0],rows[1]]
events=[('A','AT'),('AC','A'),('A','C'),('A','A'+'C'*20),('A'+'C'*20,'A'),('A','AGCT')]
def content(rows):return h+''.join(f'chr1\t{i*40+1}\t.\t{events[i][0]}\t{events[i][1]}\t30\t.\t.\tGT:AD:DP:GQ:PL:FT\t'+'\t'.join(x)+'\n' for i,x in enumerate(rows))
s=O/'input.vcf';s.write_text(content(rows));z=O/'input.vcf.gz';z.write_bytes(bgzf(s.read_bytes(),67));ok('original',['IndexFeatureFile','-I',z]);flags=['-OVI','false','--add-output-vcf-command-line','false']
def gp(pairs):return sum((['--genotype-filter-expression',e,'--genotype-filter-name',n] for e,n in pairs),[])
both=gp([('DP < 10','LowDP'),('GQ < 20','LowGQ')]);profiles=[('dp',gp([('DP < 10','LowDP')])),('gq',gp([('GQ < 20','LowGQ')])),('het',gp([('isHet == 1','Het')])),('both',both),('invert',both+['--invert-genotype-filter-expression','true']),('missing',both+['--missing-values-evaluate-as-failing','true']),('site',both+['--filter-expression','QUAL < 40.0','--filter-name','LowQual']),('clear',both+['--invalidate-previous-filters','true'])]
def compare(job):
 mode,profile=job;name,extra=profile;d=O/(mode+'-'+name);d.mkdir();outputs=[]
 for engine in ['original','rust']:
  out=d/(engine+'.vcf');ok(engine,['VariantFiltration','-V',s if mode=='plain' else z,'-O',out,*flags,*extra]);outputs.append(out.read_text())
 assert outputs[0]==outputs[1],(mode,name,outputs)
 return {'case':mode+'-'+name,'complete_vcf_exact':True}
with concurrent.futures.ThreadPoolExecutor(3) as pool:results=list(pool.map(compare,[(m,p) for m in ['plain','bgzf'] for p in profiles]))
chains=[]
for nocall in [False,True]:
 outputs=[]
 for engine in ['original','rust']:
  source=O/'plain-both'/(engine+'.vcf');out=O/(engine+'-subset-'+str(nocall)+'.vcf');table=out.with_suffix('.tsv')
  ok(engine,['SelectVariants','-V',source,'-O',out,'-sn','C','-sn','A',*flags,*(['--set-filtered-gt-to-nocall','true'] if nocall else [])]);ok(engine,['VariantsToTable','-V',out,'-O',table,*sum((['-F',x] for x in ['POS','AC','AN','AF','DP']),[]),*sum((['-GF',x] for x in ['GT','AD','DP','FT','GQ','PL']),[])]);outputs.append((out.read_text(),table.read_text()))
 assert outputs[0]==outputs[1],('chain',nocall,outputs);chains.append({'nocall':nocall,'complete_vcf_tsv_exact':True,'vcf':outputs[0][0],'tsv':outputs[0][1]})
# A called ALT carrier remains after no-call conversion so ALLELES validation is meaningful.
w=O/'workflow.vcf';w.write_text(content([(a,b,'1/1:0,20:20:40:80,40,0:PASS') for a,b,c in rows]));wz=O/'workflow.vcf.gz';wz.write_bytes(bgzf(w.read_bytes(),67));ok('original',['IndexFeatureFile','-I',wz])
fields=sum((['-F',x] for x in ['CHROM','POS','REF','ALT','FILTER','AC','AN','AF']),[])+sum((['-GF',x] for x in ['GT','DP','GQ']),[])+['-ASGF','AD','-SMA','--show-filtered'];workflows=[]
for mode,source in [('plain',w),('bgzf',wz)]:
 for nocall in [False,True]:
  d=O/('workflow-'+mode+str(nocall));d.mkdir();pre=d/'original.pre.vcf.gz';sel=d/'original.selected.vcf.gz';final=d/'original.vcf.gz';table=d/'original.tsv';site=['--filter-expression','QUAL < 40.0','--filter-name','LowQual'] if nocall else []
  ok('original',['VariantFiltration','-V',source,'-O',pre,*flags,*both]);ok('original',['IndexFeatureFile','-I',pre]);ok('original',['SelectVariants','-V',pre,'-O',sel,'-sn','C','-sn','A','-L','chr1:1-250','--set-filtered-gt-to-nocall',str(nocall).lower(),*flags])
  if site:ok('original',['IndexFeatureFile','-I',sel])
  if site:ok('original',['VariantFiltration','-V',sel,'-O',final,*flags,*site])
  else:final.write_bytes(sel.read_bytes())
  ok('original',['IndexFeatureFile','-I',final]);ok('original',['ValidateVariants','-V',final,'-Xtype','REF','-Xtype','IDS']);ok('original',['VariantsToTable','-V',final,'-O',table,*fields])
  out=d/'result';args=['RustVcfWorkflow','-V',source,'-O',out,'--sample','C','--sample','A','--interval','chr1:1-250','--show-filtered',*both,'--set-filtered-gt-to-nocall',str(nocall).lower(),*site];ok('rust',args)
  assert gzip.decompress(final.read_bytes())==gzip.decompress((out/'selected.vcf.gz').read_bytes());assert table.read_bytes()==(out/'alleles.tsv').read_bytes();assert {f.name for f in out.iterdir()}=={'selected.vcf.gz','selected.vcf.gz.tbi','alleles.tsv','run.txt'}
  before={f.name:hashlib.sha256(f.read_bytes()).hexdigest() for f in out.iterdir()};assert call('rust',args).returncode!=0;assert before=={f.name:hashlib.sha256(f.read_bytes()).hexdigest() for f in out.iterdir()};workflows.append({'case':mode+str(nocall),'complete_vcf_tsv_exact':True,'existing_preserved':True})
guards=[]
for name,badtext in [('ad-length',s.read_text().replace('3,2:5','3,2,0:5')),('pl-length',s.read_text().replace('40,10,50','40,10')),('partial-ad',s.read_text().replace('3,2:5','3,.:5')),('partial-pl',s.read_text().replace('40,10,50','40,.,50')),('negative',s.read_text().replace('40,10,50','40,-1,50')),('schema',s.read_text().replace('ID=PL,Number=G','ID=PL,Number=R'))]:
 f=O/(name+'.input.vcf');f.write_text(badtext)
 for existing in [False,True]:
  out=O/(name+str(existing)+'.vcf')
  if existing:out.write_text('previous')
  q=call('rust',['VariantFiltration','-V',f,'-O',out,*flags,*both]);assert same_as_gatk(jar,q.args,out) if q.returncode==0 else (out.read_text()=='previous' if existing else not out.exists());guards.append({'case':name,'existing':existing,'exit':q.returncode})
for name,source,extra in [('array-expression',w,gp([('AD < 10','bad')])),('missing-name',w,['--genotype-filter-expression','DP < 10']),('nocall-alone',w,['--set-filtered-gt-to-nocall','true']),('validation-no-alt',s,[*both,'--set-filtered-gt-to-nocall','true'])]:
 out=O/(name+'-result');q=call('rust',['RustVcfWorkflow','-V',source,'-O',out,'--sample','A','--sample','C',*extra]);assert q.returncode!=0 and not out.exists() and not list(O.glob('.gatk-workflow-stage-*'));guards.append({'case':name,'exit':q.returncode,'stderr':q.stderr})
assert 'ValidateVariants' in next(x['stderr'] for x in guards if x['case']=='validation-no-alt')
# Reject unsupported late alleles without discarding a preceding valid prefix.
for name,r,alt in [('long','A','A'+'C'*21),('complex','AC','ATG'),('multiallelic','A','AT,C'),('star','A','*'),('symbolic','A','<DEL>'),('bad-anchor','A','CT'),('non-dna','A','AN')]:
 lines=w.read_text().splitlines();last=lines[-1].split('\t');last[3:5]=[r,alt];lines[-1]='\t'.join(last);f=O/(name+'-late.vcf');f.write_text('\n'.join(lines)+'\n')
 for old in [False,True]:
  out=O/(name+str(old)+'.vcf')
  if old:out.write_text('previous')
  q=call('rust',['VariantFiltration','-V',f,'-O',out,*flags,*both]);assert q.returncode!=0 and (out.read_text()=='previous' if old else not out.exists());guards.append({'case':name,'existing':old,'exit':q.returncode})
 out=O/(name+'-workflow');q=call('rust',['RustVcfWorkflow','-V',f,'-O',out,'--sample','A','--sample','C',*both]);assert q.returncode!=0 and not out.exists() and not list(O.glob('.gatk-workflow-stage-*'));guards.append({'case':name+'-workflow','exit':q.returncode})
# ALT removal accepts bounded indels; overlong composition remains rejected.
out=O/'remove-unused.vcf';q=call('rust',['SelectVariants','-V',O/'long-late.vcf','-O',out,'-sn','A','-sn','C','--set-filtered-gt-to-nocall','true','--remove-unused-alternates','true',*flags]);assert q.returncode!=0 and not out.exists();guards.append({'case':'overlong-indel-remove-unused','exit':q.returncode})

races=[]
for i in range(4):
 out=O/('race-'+str(i));args=['RustVcfWorkflow','-V',w,'-O',out,'--sample','A','--sample','C',*both,'--set-filtered-gt-to-nocall','true']
 with concurrent.futures.ThreadPoolExecutor(2) as pool:qs=list(pool.map(lambda _:call('rust',args),range(2)))
 assert sorted(q.returncode for q in qs)==[0,2] and not list(O.glob('.gatk-workflow-stage-*'))
 assert gzip.decompress((out/'selected.vcf.gz').read_bytes())==gzip.decompress((O/'workflow-plainTrue/original.selected.vcf.gz').read_bytes());races.append({'case':i,'one_winner':True,'complete_vcf_exact':True})
(O/'results.json').write_text(json.dumps({'jar_sha256':digest,'events':events,'cases':results,'chains':chains,'workflows':workflows,'guards':guards,'races':races},indent=2)+'\n');print('PASS',len(results),'indel FT VCF;',len(chains),'chains;',len(workflows),'native workflows;',len(guards),'guards;',len(races),'races')
