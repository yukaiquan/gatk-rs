#!/usr/bin/env python3
"""Pinned complete VCF/TSV differential for final-VCF indel ALT removal."""
import argparse,concurrent.futures,gzip,hashlib,json,pathlib,subprocess
from bam_fixtures import bgzf
R=pathlib.Path(__file__).resolve().parents[1];p=argparse.ArgumentParser();p.add_argument('--out',type=pathlib.Path,required=True);p.add_argument('--probe',action='store_true');a=p.parse_args();O=a.out.resolve();O.mkdir(parents=True,exist_ok=False);E=R/'target/debug/gatk-rust';jar=R/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar';sha=hashlib.sha256(jar.read_bytes()).hexdigest();assert sha==json.loads((R/'docs/upstream-lock.json').read_text())['local_jar_sha256'];J=['java','-XX:-UsePerfData','-Xmx256m','-jar',str(jar)]
def call(e,args):return subprocess.run((J if e=='original' else [str(E)])+list(map(str,args)),capture_output=True,text=True,timeout=120,**({} if e=='original' else {'env':{'PATH':''}}))
def ok(e,args):
 q=call(e,args);assert q.returncode==0,(e,args,q.stderr);return q
flags=['-OVI','false','--add-output-vcf-command-line','false'];h='##fileformat=VCFv4.2\n##contig=<ID=chr1,length=500>\n'+''.join(f'##INFO=<ID={k},Number={n},Type={t},Description="{k}">\n' for k,n,t in [('AC','A','Integer'),('AN','1','Integer'),('AF','A','Float'),('DP','1','Integer')])+''.join(f'##FORMAT=<ID={k},Number={n},Type={t},Description="{k}">\n' for k,n,t in [('GT','1','String'),('AD','R','Integer'),('DP','1','Integer'),('GQ','1','Integer'),('PL','G','Integer'),('FT','1','String')])+'#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tA\tB\tC\n'
cases=[('0/0','PASS','0/0','PASS'),('0|1','PASS','0/0','PASS'),('0/1','Low','0/0','PASS'),('./.','Low','0/0','PASS'),('0/.','PASS','./.','PASS'),('./1','Low','0/0','PASS'),('0/0','Low','./.','Low'),('./.','PASS','./.','PASS')]
events=[('A','AT'),('ACGT','A'),('A','A'+'C'*20),('A'+'C'*20,'A'),('A','C'),('A','AGCT'),('AC','A'),('A','AA')];seq=list('A'*500);lines=[]
for i,((ag,af,cg,cf),(r,alt)) in enumerate(zip(cases,events)):
 pos=1+i*50;seq[pos-1:pos-1+len(r)]=r
 lines.append(f'chr1\t{pos}\t.\t{r}\t{alt}\t30\tPASS\tAC=3;AN=6;AF=0.500;DP=99\tGT:AD:DP:GQ:PL:FT\t{ag}:8,2:10:37:60,10,80:{af}\t1/1:0,20:20:50:90,40,0:PASS\t{cg}:9,1:10:30:0,30,60:{cf}\n')
s=O/'input.vcf';s.write_text(h+''.join(lines));z=O/'input.vcf.gz';z.write_bytes(bgzf(s.read_bytes(),73));ok('original',['IndexFeatureFile','-I',s]);ok('original',['IndexFeatureFile','-I',z]);ref=O/'ref.fa';ref.write_text('>chr1\n'+''.join(seq)+'\n');(O/'ref.fa.fai').write_text('chr1\t500\t6\t500\t501\n');(O/'ref.dict').write_text('@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:500\n')
profiles=[('default',[]),('trim',['--remove-unused-alternates','true']),('both',['--remove-unused-alternates','true','--set-filtered-gt-to-nocall','true']),('original',['--remove-unused-alternates','true','--keep-original-ac','true','--keep-original-dp','true']),('inside-deletion',['--remove-unused-alternates','true','-L','chr1:152-153'])]
def compare(job):
 mode,(name,extra)=job;d=O/(mode+'-'+name);d.mkdir();outs=[];codes=[]
 for e in ['original','rust']:
  out=d/(e+'.vcf');q=call(e,['SelectVariants','-V',s if mode=='plain' else z,'-O',out,'-sn','C','-sn','A',*flags,*extra]);codes.append(q.returncode);outs.append(out.read_text() if q.returncode==0 else q.stderr)
 match=codes==[0,0] and outs[0]==outs[1]
 if not a.probe:assert match,(mode,name,outs)
 return {'case':mode+'-'+name,'codes':codes,'complete_vcf_exact':match,'original':outs[0],'rust':outs[1]}
with concurrent.futures.ThreadPoolExecutor(3) as pool:results=list(pool.map(compare,[(m,p) for m in ['plain','bgzf'] for p in profiles]))
(O/'results.json').write_text(json.dumps({'jar_sha256':sha,'cases':results},indent=2)+'\n')
print('comparisons',len(results),'matched',sum(x['complete_vcf_exact'] for x in results),flush=True)
if a.probe:raise SystemExit
# Keep actual retained ALT carriers in successful workflow inputs; the other fixture
# deliberately tests unobserved retained ALT as a validation failure.
w=O/'workflow.vcf';w.write_text(h+''.join(x for i,x in enumerate(lines) if i not in [2,5]));wz=O/'workflow.vcf.gz';wz.write_bytes(bgzf(w.read_bytes(),73));ok('original',['IndexFeatureFile','-I',w]);ok('original',['IndexFeatureFile','-I',wz])
fields=sum((['-F',x] for x in ['CHROM','POS','REF','ALT','FILTER','AC','AN','AF']),[])+sum((['-GF',x] for x in ['GT','DP','GQ']),[])+['-ASGF','AD','-SMA','--show-filtered'];gp=['--genotype-filter-expression','GQ < 35','--genotype-filter-name','LowGQ'];workflows=[]
for mode,source in [('plain',w),('bgzf',wz)]:
 for profile in ['whole','nocall','inside-deletion']:
  d=O/('workflow-'+mode+'-'+profile);d.mkdir();v=source;extra=[];iv=['chr1:152-153'] if profile=='inside-deletion' else []
  if profile=='nocall':
   v=d/'original.pre.vcf.gz';ok('original',['VariantFiltration','-V',source,'-O',v,*gp,*flags]);ok('original',['IndexFeatureFile','-I',v]);extra=['--set-filtered-gt-to-nocall','true']
  final=d/'original.vcf.gz';table=d/'original.tsv';ok('original',['SelectVariants','-V',v,'-O',final,'-sn','C','-sn','A','--remove-unused-alternates','true',*extra,*sum((['-L',r] for r in iv),[]),*flags]);ok('original',['IndexFeatureFile','-I',final]);ok('original',['ValidateVariants','-V',final,'-R',ref]);ok('original',['VariantsToTable','-V',final,'-O',table,*fields])
  out=d/'result';args=['RustVcfWorkflow','-V',source,'-O',out,'--sample','C','--sample','A','--reference',ref,'--show-filtered','--remove-unused-alternates','true',*sum((['--interval',r] for r in iv),[]),*(gp+extra if profile=='nocall' else [])];ok('rust',args)
  assert gzip.decompress(final.read_bytes())==gzip.decompress((out/'selected.vcf.gz').read_bytes()),d
  assert table.read_bytes()==(out/'alleles.tsv').read_bytes(),d
  ok('original',['ValidateVariants','-V',out/'selected.vcf.gz','-R',ref]);before={f.name:hashlib.sha256(f.read_bytes()).hexdigest() for f in out.iterdir()};assert call('rust',args).returncode!=0;assert before=={f.name:hashlib.sha256(f.read_bytes()).hexdigest() for f in out.iterdir()}
  workflows.append({'case':mode+'-'+profile,'complete_vcf_tsv_exact':True,'existing_preserved':True,'vcf':gzip.decompress(final.read_bytes()).decode(),'tsv':table.read_text()})
guards=[]
for name,r,alt in [('long','A','A'+'C'*21),('complex','AC','ATG'),('multi','A','AT,C'),('symbolic','A','<DEL>')]:
 f=O/(name+'-late.vcf');last=lines[-1].split('\t');last[3:5]=[r,alt];f.write_text(s.read_text()+ '\t'.join(last).replace('chr1\t351','chr1\t401'))
 for old in [False,True]:
  out=O/(name+str(old)+'.vcf')
  if old:out.write_text('previous')
  q=call('rust',['SelectVariants','-V',f,'-O',out,'-sn','A','-sn','C','--remove-unused-alternates','true',*flags]);assert q.returncode!=0 and (out.read_text()=='previous' if old else not out.exists());guards.append({'case':name,'existing':old,'exit':q.returncode})
 out=O/(name+'-result');q=call('rust',['RustVcfWorkflow','-V',f,'-O',out,'--sample','A','--sample','C','--remove-unused-alternates','true']);assert q.returncode!=0 and not out.exists() and not list(O.glob('.gatk-workflow-stage-*'));guards.append({'case':name+'-workflow','exit':q.returncode})
for name,source,extra in [('retained-unobserved-alt',s,[*gp,'--set-filtered-gt-to-nocall','true']),('bad-bool',w,['--remove-unused-alternates','maybe']),('duplicate-option',w,['--remove-unused-alternates','true'])]:
 out=O/(name+'-result');q=call('rust',['RustVcfWorkflow','-V',source,'-O',out,'--sample','A','--sample','C','--remove-unused-alternates','true',*extra]);assert q.returncode!=0 and not out.exists() and not list(O.glob('.gatk-workflow-stage-*'))
 if name=='retained-unobserved-alt':assert 'ValidateVariants' in q.stderr
 guards.append({'case':name,'exit':q.returncode,'stderr':q.stderr})
races=[]
for i in range(3):
 out=O/('race-'+str(i));args=['RustVcfWorkflow','-V',wz,'-O',out,'--sample','C','--sample','A','--reference',ref,'--show-filtered','--remove-unused-alternates','true']
 with concurrent.futures.ThreadPoolExecutor(2) as pool:qs=list(pool.map(lambda _:call('rust',args),range(2)))
 assert sorted(q.returncode for q in qs)==[0,2] and not list(O.glob('.gatk-workflow-stage-*'));expected=next(x for x in workflows if x['case']=='bgzf-whole');assert gzip.decompress((out/'selected.vcf.gz').read_bytes()).decode()==expected['vcf'];assert (out/'alleles.tsv').read_text()==expected['tsv'];races.append({'one_winner_complete':True})
(O/'results.json').write_text(json.dumps({'jar_sha256':sha,'cases':results,'workflows':workflows,'guards':guards,'races':races},indent=2)+'\n');print('PASS',len(results),'subset VCF;',len(workflows),'workflows;',len(guards),'guards;',len(races),'races')
