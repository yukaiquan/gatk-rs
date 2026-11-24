#!/usr/bin/env python3
"""Final-VCF two-ALT SNP/short-indel payload differential; no calling."""
import argparse,concurrent.futures,gzip,hashlib,json,pathlib,subprocess
from bam_fixtures import bgzf
R=pathlib.Path(__file__).resolve().parents[1];p=argparse.ArgumentParser();p.add_argument('--out',type=pathlib.Path,required=True);p.add_argument('--probe',action='store_true');a=p.parse_args();O=a.out.resolve();O.mkdir(parents=True,exist_ok=False);E=R/'target/debug/gatk-rust';jar=R/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar';sha=hashlib.sha256(jar.read_bytes()).hexdigest();assert sha==json.loads((R/'docs/upstream-lock.json').read_text())['local_jar_sha256'];J=['java','-XX:-UsePerfData','-Xmx256m','-jar',str(jar)]
def call(e,args):return subprocess.run((J if e=='original' else [str(E)])+list(map(str,args)),capture_output=True,text=True,timeout=120,**({} if e=='original' else {'env':{'PATH':''}}))
def ok(e,args):
 q=call(e,args);assert q.returncode==0,(e,args,q.stderr);return q
flags=['-OVI','false','--add-output-vcf-command-line','false'];h='##fileformat=VCFv4.2\n##contig=<ID=chr1,length=500>\n'+''.join(f'##INFO=<ID={k},Number={n},Type={t},Description="{k}">\n' for k,n,t in [('AC','A','Integer'),('AN','1','Integer'),('AF','A','Float'),('DP','1','Integer')])+''.join(f'##FORMAT=<ID={k},Number={n},Type={t},Description="{k}">\n' for k,n,t in [('GT','1','String'),('AD','R','Integer'),('DP','1','Integer'),('GQ','1','Integer'),('PL','G','Integer'),('FT','1','String')])+'#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tA\tB\tC\n'
events=[('A','AT,C'),('AC','A,AT'),('A','AT,AGG'),('ACG','A,AC'),('AC','A,ACT'),('A','A'+'C'*20+',T'),('A'+'C'*20,'A,'+'A'+'C'*19+'T'),('A','C,G')];gts=['0/1','0/2','1|2','./.','./2','0/.','0/2','0/1'];seq=list('A'*500);sources={}
for reverse in [False,True]:
 rows=[]
 for i,((r,alt),gt) in enumerate(zip(events,gts)):
  pos=1+i*50;seq[pos-1:pos-1+len(r)]=r
  # Reversed input is another valid index-oriented fixture, not text relabeling of GT.
  if reverse:alt=','.join(reversed(alt.split(',')))
  ft='Low' if i in [2,4] else 'PASS'
  rows.append(f'chr1\t{pos}\t.\t{r}\t{alt}\t30\tPASS\tAC=2,2;AN=6;AF=0.333,0.333;DP=60\tGT:AD:DP:GQ:PL:FT\t{gt}:8,3,9:20:37:60,40,20,30,10,0:{ft}\t0/0:20,0,0:20:40:0,20,40,60,80,100:PASS\t1/2:2,10,8:20:40:90,80,70,60,0,50:PASS\n')
 s=O/('reverse' if reverse else 'forward');s=s.with_suffix('.vcf');s.write_text(h+''.join(rows));z=s.with_suffix('.vcf.gz');z.write_bytes(bgzf(s.read_bytes(),79));ok('original',['IndexFeatureFile','-I',s]);ok('original',['IndexFeatureFile','-I',z]);sources[('reverse' if reverse else 'forward','plain')]=s;sources[('reverse' if reverse else 'forward','bgzf')]=z
ref=O/'ref.fa';ref.write_text('>chr1\n'+''.join(seq)+'\n');(O/'ref.fa.fai').write_text('chr1\t500\t6\t500\t501\n');(O/'ref.dict').write_text('@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:500\n')
profiles=[('AC',['-sn','C','-sn','A']),('A',['-sn','A']),('nocall',['-sn','A','-sn','C','--set-filtered-gt-to-nocall','true']),('original',['-sn','C','-sn','A','--keep-original-ac','true','--keep-original-dp','true'])]
def compare(job):
 key,(name,extra)=job;d=O/('-'.join(key)+'-'+name);d.mkdir();outs=[];codes=[]
 for e in ['original','rust']:
  out=d/(e+'.vcf');q=call(e,['SelectVariants','-V',sources[key],'-O',out,*extra,*flags]);codes.append(q.returncode);outs.append(out.read_text() if q.returncode==0 else q.stderr)
 match=codes==[0,0] and outs[0]==outs[1]
 if not a.probe:assert match,(key,name,outs)
 return {'case':'-'.join(key)+'-'+name,'codes':codes,'complete_vcf_exact':match,'original':outs[0],'rust':outs[1]}
with concurrent.futures.ThreadPoolExecutor(3) as pool:results=list(pool.map(compare,[(k,p) for k in sources for p in profiles]))
# Independent original witness: dropping an indel ALT can trim REF and move POS.
trim=O/'original-trim.vcf';ok('original',['SelectVariants','-V',sources[('forward','plain')],'-O',trim,'-sn','A','--remove-unused-alternates','true',*flags]);trimrows=[x for x in trim.read_text().splitlines() if not x.startswith('#')];assert any(x.startswith('chr1\t52\t.\tC\tT\t') for x in trimrows)
report={'jar_sha256':sha,'events':events,'cases':results,'original_trim_witness':trimrows};(O/'results.json').write_text(json.dumps(report,indent=2)+'\n');print('comparisons',len(results),'matched',sum(x['complete_vcf_exact'] for x in results),flush=True)
if a.probe:raise SystemExit
fields=sum((['-F',x] for x in ['CHROM','POS','REF','ALT','FILTER','AC','AN','AF']),[])+sum((['-GF',x] for x in ['GT','DP','GQ']),[])+['-ASGF','AD','-SMA','--show-filtered'];workflows=[]
for key,source in sources.items():
 for profile in (['whole','interval','site'] if key[1]=='bgzf' else ['whole']):
  d=O/('workflow-'+'-'.join(key)+'-'+profile);d.mkdir();iv=['chr1:152-153'] if profile=='interval' else [];site=['--filter-expression','QUAL < 40.0','--filter-name','LowQual'] if profile=='site' else [];selected=d/'original.selected.vcf.gz';final=d/'original.vcf.gz';table=d/'original.tsv'
  ok('original',['SelectVariants','-V',source,'-O',selected,'-sn','C','-sn','A',*sum((['-L',r] for r in iv),[]),*flags]);ok('original',['IndexFeatureFile','-I',selected])
  if site:ok('original',['VariantFiltration','-V',selected,'-O',final,*site,*flags])
  else:final.write_bytes(selected.read_bytes())
  ok('original',['IndexFeatureFile','-I',final]);ok('original',['ValidateVariants','-V',final,'-R',ref]);ok('original',['VariantsToTable','-V',final,'-O',table,*fields])
  out=d/'result';args=['RustVcfWorkflow','-V',source,'-O',out,'--sample','C','--sample','A','--reference',ref,'--show-filtered',*sum((['--interval',r] for r in iv),[]),*site];ok('rust',args)
  assert gzip.decompress(final.read_bytes())==gzip.decompress((out/'selected.vcf.gz').read_bytes()),d
  assert table.read_bytes()==(out/'alleles.tsv').read_bytes(),d
  ok('original',['ValidateVariants','-V',out/'selected.vcf.gz','-R',ref]);before={f.name:hashlib.sha256(f.read_bytes()).hexdigest() for f in out.iterdir()};assert call('rust',args).returncode!=0;assert before=={f.name:hashlib.sha256(f.read_bytes()).hexdigest() for f in out.iterdir()}
  workflows.append({'case':'-'.join(key)+'-'+profile,'complete_vcf_tsv_exact':True,'existing_preserved':True,'vcf':gzip.decompress(final.read_bytes()).decode(),'tsv':table.read_text()})
guards=[];base=sources[('forward','plain')].read_text()
for name,r,alt in [('long','A','A'+'C'*21+',T'),('complex','AC','A,TG'),('three-alt','A','AT,C,G'),('duplicate','A','AT,AT'),('symbolic','A','AT,<DEL>'),('non-dna','A','AN,C')]:
 ls=base.splitlines();last=ls[-1].split('\t');last[3:5]=[r,alt];f=O/(name+'.vcf');f.write_text(base+'\t'.join(last).replace('chr1\t351','chr1\t401')+'\n')
 for old in [False,True]:
  out=O/(name+str(old)+'.vcf')
  if old:out.write_text('previous')
  q=call('rust',['SelectVariants','-V',f,'-O',out,'-sn','A','-sn','C',*flags]);assert q.returncode!=0 and (out.read_text()=='previous' if old else not out.exists());guards.append({'case':name,'existing':old,'exit':q.returncode})
 out=O/(name+'-result');q=call('rust',['RustVcfWorkflow','-V',f,'-O',out,'--sample','A','--sample','C']);assert q.returncode!=0 and not out.exists() and not list(O.glob('.gatk-workflow-stage-*'));guards.append({'case':name+'-workflow','exit':q.returncode})
for name,extra in [('trim',['--remove-unused-alternates','true']),('genotype',['--genotype-filter-expression','DP < 10','--genotype-filter-name','LowDP'])]:
 out=O/(name+'-result');q=call('rust',['RustVcfWorkflow','-V',O/'long.vcf' if name=='trim' else sources[('forward','plain')],'-O',out,'--sample','A','--sample','C',*extra]);assert q.returncode!=0 and not out.exists() and not list(O.glob('.gatk-workflow-stage-*'));guards.append({'case':name,'exit':q.returncode,'stderr':q.stderr})
# Reference validation is still mandatory when requested and must fail after selection.
f=O/'bad-ref.vcf';f.write_text(base.replace('chr1\t351\t.\tA\tC,G','chr1\t351\t.\tT\tC,G'));out=O/'bad-ref-result';q=call('rust',['RustVcfWorkflow','-V',f,'-O',out,'--sample','A','--sample','C','--reference',ref]);assert q.returncode!=0 and 'ValidateVariants' in q.stderr and not out.exists() and not list(O.glob('.gatk-workflow-stage-*'));guards.append({'case':'late-reference','exit':q.returncode})
races=[]
for i in range(3):
 out=O/('race-'+str(i));args=['RustVcfWorkflow','-V',sources[('forward','bgzf')],'-O',out,'--sample','C','--sample','A','--reference',ref,'--show-filtered']
 with concurrent.futures.ThreadPoolExecutor(2) as pool:qs=list(pool.map(lambda _:call('rust',args),range(2)))
 assert sorted(q.returncode for q in qs)==[0,2] and not list(O.glob('.gatk-workflow-stage-*'));expected=next(x for x in workflows if x['case']=='forward-bgzf-whole');assert gzip.decompress((out/'selected.vcf.gz').read_bytes()).decode()==expected['vcf'];assert (out/'alleles.tsv').read_text()==expected['tsv'];races.append({'one_winner_complete':True})
report.update(workflows=workflows,guards=guards,races=races);(O/'results.json').write_text(json.dumps(report,indent=2)+'\n');print('PASS',len(results),'subset VCF;',len(workflows),'workflows;',len(guards),'guards;',len(races),'races')
