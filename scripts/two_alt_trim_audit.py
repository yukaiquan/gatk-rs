#!/usr/bin/env python3
"""Two-ALT short-indel trimming, coordinates and publication differential."""
import argparse,concurrent.futures,gzip,hashlib,json,pathlib,subprocess
from bam_fixtures import bgzf
R=pathlib.Path(__file__).resolve().parents[1];p=argparse.ArgumentParser();p.add_argument('--out',type=pathlib.Path,required=True);p.add_argument('--probe',action='store_true');a=p.parse_args();O=a.out.resolve();O.mkdir(parents=True,exist_ok=False);E=R/'target/debug/gatk-rust';jar=R/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar';sha=hashlib.sha256(jar.read_bytes()).hexdigest();assert sha==json.loads((R/'docs/upstream-lock.json').read_text())['local_jar_sha256'];J=['java','-XX:-UsePerfData','-Xmx256m','-jar',str(jar)]
def call(e,args):return subprocess.run((J if e=='original' else [str(E)])+list(map(str,args)),capture_output=True,text=True,timeout=120,**({} if e=='original' else {'env':{'PATH':''}}))
def ok(e,args):
 q=call(e,args);assert q.returncode==0,(e,args,q.stderr);return q
flags=['-OVI','false','--add-output-vcf-command-line','false'];h='##fileformat=VCFv4.2\n##contig=<ID=chr1,length=500>\n'+''.join(f'##INFO=<ID={k},Number={n},Type={t},Description="{k}">\n' for k,n,t in [('AC','A','Integer'),('AN','1','Integer'),('AF','A','Float'),('DP','1','Integer')])+''.join(f'##FORMAT=<ID={k},Number={n},Type={t},Description="{k}">\n' for k,n,t in [('GT','1','String'),('AD','R','Integer'),('DP','1','Integer'),('GQ','1','Integer'),('PL','G','Integer'),('FT','1','String')])+'#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tA\tB\tC\n'
events=[('AC','A,AT','0/2','PASS'),('AGT','A,ACT','0/2','PASS'),('AAA','A,AAAA','0/2','PASS'),('ACG','A,AC','0/2','PASS'),('AC','ACT,ACG','1|2','PASS'),('AC','ACT,ACG','0/1','PASS'),('AC','A,AT','0/0','PASS'),('AC','A,AT','0/2','Low'),('AC','A,AT','./2','PASS'),('AC','A,AT','./.','PASS'),('AC','A,AT','0/2','PASS')];seq=list('A'*500);lines=[]
for i,(r,alt,gt,ft) in enumerate(events):
 pos=499 if i==10 else 1+i*40;seq[pos-1:pos-1+len(r)]=r
 lines.append(f'chr1\t{pos}\t.\t{r}\t{alt}\t30\tPASS\tAC=2,2;AN=6;AF=0.333,0.333;DP=60\tGT:AD:DP:GQ:PL:FT\t{gt}:8,3,9:20:37:60,40,20,30,10,0:{ft}\t0/0:20,0,0:20:40:0,20,40,60,80,100:PASS\t0/0:20,0,0:20:40:0,20,40,60,80,100:PASS\n')
s=O/'input.vcf';s.write_text(h+''.join(lines));z=O/'input.vcf.gz';z.write_bytes(bgzf(s.read_bytes(),79));ok('original',['IndexFeatureFile','-I',s]);ok('original',['IndexFeatureFile','-I',z]);ref=O/'ref.fa';ref.write_text('>chr1\n'+''.join(seq)+'\n');(O/'ref.fa.fai').write_text('chr1\t500\t6\t500\t501\n');(O/'ref.dict').write_text('@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:500\n')
profiles=[('trim',[]),('nocall',['--set-filtered-gt-to-nocall','true']),('original',['--keep-original-ac','true','--keep-original-dp','true']),('anchor',['-L','chr1:1-1']),('shifted',['-L','chr1:2-2'])]
def compare(job):
 mode,(name,extra)=job;d=O/(mode+'-'+name);d.mkdir();outs=[];codes=[]
 for e in ['original','rust']:
  out=d/(e+'.vcf');q=call(e,['SelectVariants','-V',s if mode=='plain' else z,'-O',out,'-sn','C','-sn','A','--remove-unused-alternates','true',*extra,*flags]);codes.append(q.returncode);outs.append(out.read_text() if q.returncode==0 else q.stderr)
 match=codes==[0,0] and outs[0]==outs[1]
 if not a.probe:assert match,(mode,name,outs)
 return {'case':mode+'-'+name,'codes':codes,'complete_vcf_exact':match,'original':outs[0],'rust':outs[1]}
with concurrent.futures.ThreadPoolExecutor(3) as pool:results=list(pool.map(compare,[(m,p) for m in ['plain','bgzf'] for p in profiles]))
report={'jar_sha256':sha,'cases':results};(O/'results.json').write_text(json.dumps(report,indent=2)+'\n');print('comparisons',len(results),'matched',sum(x['complete_vcf_exact'] for x in results),flush=True)
if a.probe:raise SystemExit
w=O/'workflow.vcf';w.write_text(h+''.join(x for i,x in enumerate(lines) if i!=7));wz=O/'workflow.vcf.gz';wz.write_bytes(bgzf(w.read_bytes(),79));ok('original',['IndexFeatureFile','-I',w]);ok('original',['IndexFeatureFile','-I',wz]);fields=sum((['-F',x] for x in ['CHROM','POS','REF','ALT','FILTER','AC','AN','AF']),[])+sum((['-GF',x] for x in ['GT','DP','GQ']),[])+['-ASGF','AD','-SMA','--show-filtered'];workflows=[]
for mode,source in [('plain',w),('bgzf',wz)]:
 for profile,regions in [('whole',[]),('anchor',['chr1:1-1','chr1:499-499']),('shifted',['chr1:2-2','chr1:500-500'])]:
  d=O/('workflow-'+mode+'-'+profile);d.mkdir();final=d/'original.vcf.gz';table=d/'original.tsv';iv=sum((['-L',r] for r in regions),[])
  ok('original',['SelectVariants','-V',source,'-O',final,'-sn','C','-sn','A','--remove-unused-alternates','true',*iv,*flags]);ok('original',['IndexFeatureFile','-I',final]);ok('original',['ValidateVariants','-V',final,'-R',ref]);ok('original',['VariantsToTable','-V',final,'-O',table,*fields])
  out=d/'result';args=['RustVcfWorkflow','-V',source,'-O',out,'--sample','C','--sample','A','--reference',ref,'--show-filtered','--remove-unused-alternates','true',*sum((['--interval',r] for r in regions),[])];ok('rust',args)
  assert gzip.decompress(final.read_bytes())==gzip.decompress((out/'selected.vcf.gz').read_bytes()),d
  assert table.read_bytes()==(out/'alleles.tsv').read_bytes(),d
  ok('original',['ValidateVariants','-V',out/'selected.vcf.gz','-R',ref]);before={f.name:hashlib.sha256(f.read_bytes()).hexdigest() for f in out.iterdir()};assert call('rust',args).returncode!=0;assert before=={f.name:hashlib.sha256(f.read_bytes()).hexdigest() for f in out.iterdir()}
  workflows.append({'case':mode+'-'+profile,'complete_vcf_tsv_exact':True,'existing_preserved':True,'vcf':gzip.decompress(final.read_bytes()).decode(),'tsv':table.read_text()})
# Neighboring records: equal starts are stable and crossing records now reorder.
neighbors=[];guards=[]
for name,firstref,firstalt in [('tie','AC','A,AT'),('reverse','ACGT','A,ACGA')]:
 first=lines[0].split('\t');first[3:5]=[firstref,firstalt];second=lines[0].split('\t');second[1]='2';second[3:5]=['C','G,T'];second[9]='1/2:8,3,9:20:37:60,40,20,30,10,0:PASS';f=O/(name+'.vcf');f.write_text(h+'\t'.join(first)+'\t'.join(second))
 original=O/(name+'.original.vcf');q=call('original',['SelectVariants','-V',f,'-O',original,'-sn','A','-sn','C','--remove-unused-alternates','true',*flags]);oracle=original.read_text() if q.returncode==0 else q.stderr
 if name=='tie':
  out=O/'tie.rust.vcf.gz';ok('rust',['SelectVariants','-V',f,'-O',out,'-sn','A','-sn','C','--remove-unused-alternates','true',*flags]);assert q.returncode==0 and gzip.decompress(out.read_bytes()).decode()==oracle;ok('rust',['IndexFeatureFile','-I',out]);ok('original',['CountVariants','-V',out]);neighbors.append({'case':name,'complete_vcf_exact':True})
 else:
  out=O/'reverse.rust.vcf.gz';ok('rust',['SelectVariants','-V',f,'-O',out,'-sn','A','-sn','C','--remove-unused-alternates','true',*flags]);assert q.returncode==0 and gzip.decompress(out.read_bytes()).decode()==oracle;ok('rust',['IndexFeatureFile','-I',out]);ok('original',['CountVariants','-V',out])
  bad=O/'reverse-overlong.vcf';bad.write_text(f.read_text().replace('ACGT','A'*22));f=bad
  for old in [False,True]:
   out=O/('reverse'+str(old)+'.vcf')
   if old:out.write_text('previous')
   r=call('rust',['SelectVariants','-V',f,'-O',out,'-sn','A','-sn','C','--remove-unused-alternates','true',*flags]);assert r.returncode!=0 and 'subset requires' in r.stderr and (out.read_text()=='previous' if old else not out.exists());guards.append({'case':'overlong','existing':old,'exit':r.returncode})
  out=O/'reverse-result';r=call('rust',['RustVcfWorkflow','-V',f,'-O',out,'--sample','A','--sample','C','--remove-unused-alternates','true']);assert r.returncode!=0 and not out.exists() and not list(O.glob('.gatk-workflow-stage-*'));guards.append({'case':'overlong-workflow','exit':r.returncode});neighbors.append({'case':name,'original_exit':q.returncode,'original_output_or_error':oracle,'complete_vcf_exact':True})
for name,r,alt in [('long','A','A'+'C'*21+',T'),('complex','AC','A,TG'),('third-alt','A','AT,C,G'),('symbolic','A','AT,*')]:
 last=lines[-1].split('\t');last[3:5]=[r,alt];f=O/(name+'.vcf');f.write_text(h+''.join(lines[:-1])+'\t'.join(last));out=O/(name+'-result');q=call('rust',['RustVcfWorkflow','-V',f,'-O',out,'--sample','A','--sample','C','--remove-unused-alternates','true']);assert q.returncode!=0 and not out.exists() and not list(O.glob('.gatk-workflow-stage-*'));guards.append({'case':name,'exit':q.returncode})
f=O/'bad-ref.vcf';f.write_text(w.read_text().replace('chr1\t499\t.\tAC\tA,AT','chr1\t499\t.\tAG\tA,AT'));out=O/'bad-ref-result';q=call('rust',['RustVcfWorkflow','-V',f,'-O',out,'--sample','A','--sample','C','--remove-unused-alternates','true','--reference',ref]);assert q.returncode!=0 and 'ValidateVariants' in q.stderr and not out.exists() and not list(O.glob('.gatk-workflow-stage-*'));guards.append({'case':'late-reference','exit':q.returncode})
races=[]
for i in range(3):
 out=O/('race-'+str(i));args=['RustVcfWorkflow','-V',wz,'-O',out,'--sample','C','--sample','A','--reference',ref,'--show-filtered','--remove-unused-alternates','true']
 with concurrent.futures.ThreadPoolExecutor(2) as pool:qs=list(pool.map(lambda _:call('rust',args),range(2)))
 assert sorted(q.returncode for q in qs)==[0,2] and not list(O.glob('.gatk-workflow-stage-*'));expected=next(x for x in workflows if x['case']=='bgzf-whole');assert gzip.decompress((out/'selected.vcf.gz').read_bytes()).decode()==expected['vcf'];assert (out/'alleles.tsv').read_text()==expected['tsv'];races.append({'one_winner_complete':True})
report.update(workflows=workflows,neighbors=neighbors,guards=guards,races=races);(O/'results.json').write_text(json.dumps(report,indent=2)+'\n');print('PASS',len(results),'VCF;',len(workflows),'workflows;',len(guards),'guards;',len(races),'races')
