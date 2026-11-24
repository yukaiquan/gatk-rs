#!/usr/bin/env python3
"""Separate retained-ALT equivalence and original-only unused-ALT diagnostics."""
import argparse,concurrent.futures,hashlib,json,pathlib,subprocess
R=pathlib.Path(__file__).resolve().parents[1];p=argparse.ArgumentParser();p.add_argument('--out',type=pathlib.Path,required=True);p.add_argument('--reuse',type=pathlib.Path);p.add_argument('--oracle-only',action='store_true');a=p.parse_args();O=a.out.resolve();O.mkdir(parents=True,exist_ok=False)
J=R/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar';sha=hashlib.sha256(J.read_bytes()).hexdigest();assert sha==json.loads((R/'docs/upstream-lock.json').read_text())['local_jar_sha256'];E=R/'target/debug/gatk-rust';flags=['-OVI','false','--add-output-vcf-command-line','false']
h='##fileformat=VCFv4.2\n##contig=<ID=chr1,length=1000>\n'+''.join(f'##INFO=<ID={k},Number={n},Type={t},Description="{k}">\n' for k,n,t in [('AC','A','Integer'),('AF','A','Float'),('AN','1','Integer'),('DP','1','Integer')])+''.join(f'##FORMAT=<ID={k},Number={n},Type={t},Description="{k}">\n' for k,n,t in [('GT','1','String'),('AD','R','Integer'),('DP','1','Integer'),('GQ','1','Integer'),('PL','G','Integer')])
gts=['0/0','0/1','0/2','1/1','1/2','2/2','2|0','.|2','1/.','./.']
inputs={}
for name,n,alt,reverse in [('three',3,'C,G',False),('alt-swapped',3,'G,C',False),('columns-reversed',3,'C,G',True),('two',2,'C,G',False),('many',128,'C,G',True)]:
 names=[f's{i:03}' for i in range(n)];order=list(reversed(range(n))) if reverse else list(range(n));lines=[h.rstrip(),'#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t'+'\t'.join(names[i] for i in order)]
 for row,gt in enumerate(gts):
  gs=[]
  for i in range(n):
   call=gt if i==0 else gts[(row+i*3)%len(gts)]
   values=[call,'3,5,7',str(i%13),str(100+row),'60,40,20,30,10,0']
   if row==7:values=[call,'.','.','.','.']
   if row==8:values=[call,'.',str(i%13),'.','10,20,30,40,50,60']
   if i==1 and row%3==0:values=[call]
   while values[-1]=='.':values.pop()
   gs.append(':'.join(values))
  lines.append(f'chr1\t{row+1}\tr{row}\tA\t{alt}\t30\tPASS\t'+('AC=1,4;AF=0.167,0.667;AN=6;DP=40' if row%2==0 else '.')+'\tGT:AD:DP:GQ:PL\t'+'\t'.join(gs[i] for i in order))
 path=O/(name+'.vcf');path.write_text('\n'.join(lines)+'\n');inputs[name]=path
v=O/'mixed.vcf';v.write_text(inputs['three'].read_text()+'chr1\t20\tsingle\tA\tC\t30\tPASS\tAC=1;AF=0.250;AN=4;DP=8\tGT:AD:DP:GQ:PL\t0/1:4,4:8:40:40,0,60\t./.\t0/0:3,0:3:20:0,20,40\n');inputs['mixed']=v
jobs=[]
for label,path in inputs.items():
 profiles=[('first',['-sn','s000']),('second',['-sn','s001']),('original',['-sn','s000','--keep-original-ac','--keep-original-dp'])]
 if label!='two':profiles += [('reverse',['-sn','s002','-sn','s000'])]
 if label=='many':profiles += [('max',sum((['-sn',f's{i:03}'] for i in range(127)),[]))]
 for name,args in profiles:jobs.append((label+'-'+name,path,args,False))
for label in ['three','alt-swapped']:
 jobs.append((label+'-remove',inputs[label],['-sn','s000','--remove-unused-alternates'],True))
prior=json.loads((a.reuse/'results.json').read_text()) if a.reuse else None
if prior:assert prior['jar_sha256']==sha
def read(p):
 lines=p.read_text().splitlines();return sorted(x for x in lines if x.startswith('##')),[x for x in lines if not x.startswith('##')]
def job(item):
 name,path,args,removal=item;digest=hashlib.sha256(path.read_bytes()).hexdigest()
 if prior and any(c['case']==name for c in prior['cases']):
  c=next(c for c in prior['cases'] if c['case']==name);assert c['input_sha256']==digest and c['args']==args;code,header,expected=c['original_exit'],c['header'],c['original']
 else:
  dest=O/(name+'.java.vcf');q=subprocess.run(['java','-XX:-UsePerfData','-Xmx512m','-jar',str(J),'SelectVariants','-V',str(path),'-O',str(dest),*flags,*args],capture_output=True,text=True,timeout=120);code=q.returncode;(O/(name+'.stderr')).write_text(q.stderr);header,expected=read(dest) if code==0 else ([],[])
 dest=O/(name+'.rust.vcf')
 if removal:dest.write_text('preserve\n')
 q=subprocess.run([str(E),'SelectVariants','-V',str(path),'-O',str(dest),*flags,*args],env={'PATH':''},capture_output=True,text=True);rh,actual=read(dest) if q.returncode==0 else ([],[])
 match=code==q.returncode==0 and header==rh and expected==actual
 refusal=removal and q.returncode!=0 and dest.read_text()=='preserve\n'
 return dict(case=name,args=args,input_sha256=digest,original_exit=code,header=header,original=expected,rust_exit=q.returncode,rust=actual,error=q.stderr.strip(),match=match,removal_diagnostic=removal,refusal_preserves_existing=refusal)
with concurrent.futures.ThreadPoolExecutor(max_workers=3) as pool:cases=list(pool.map(job,jobs))
report=dict(jar_sha256=sha,cases=cases);(O/'results.json').write_text(json.dumps(report,indent=2)+'\n');print([(c['case'],c['original_exit'],c['match'],c['refusal_preserves_existing']) for c in cases],flush=True)
if not a.oracle_only:assert all(c['match'] if not c['removal_diagnostic'] else c['original_exit']==0 and c['refusal_preserves_existing'] for c in cases)

if not a.oracle_only:
 guards=[]
 def snapshot():return {str(p):hashlib.sha256(p.read_bytes()).hexdigest() for p in O.iterdir() if p.is_file()}
 base=inputs['three'].read_text();last=base.splitlines()[-1]
 def reject(name,text,args=None):
  source=O/(name+'.vcf');source.write_text(text)
  for exists in (False,True):
   dest=O/(name+str(exists)+'.out.vcf')
   if exists:dest.write_text('preserve\n')
   before=snapshot();q=subprocess.run([str(E),'SelectVariants','-V',str(source),'-O',str(dest),*flags,*(args or ['-sn','s000'])],env={'PATH':''},capture_output=True,text=True)
   assert q.returncode!=0 and snapshot()==before,(name,q.stderr)
   guards.append(dict(case=name,existing=exists,exit=q.returncode,error=q.stderr.strip()))
 for name,value in [('out-of-range','0/3:1,2,3:6:30:60,40,20,30,10,0'),('haploid','2:1,2,3:6:30:60,40,20,30,10,0'),('ad-short','0/2:1,2:6:30:60,40,20,30,10,0'),('ad-long','0/2:1,2,3,4:6:30:60,40,20,30,10,0'),('ad-partial','0/2:1,.,3:6:30:60,40,20,30,10,0'),('pl-short','0/2:1,2,3:6:30:60,40,20'),('pl-long','0/2:1,2,3:6:30:60,40,20,30,10,0,90'),('pl-negative','0/2:1,2,3:6:30:60,40,-1,30,10,0')]:
  reject(name,base+last.rsplit('\t',1)[0]+'\t'+value+'\n')
 for name,alt in [('duplicate-alt','C,C'),('reference-alt','A,G'),('three-alt','C,G,T'),('indel-alt','C,AT'),('symbolic-alt','C,<NON_REF>')]:reject(name,base+last.replace('\tC,G\t','\t'+alt+'\t')+'\n')
 for name,info in [('ac-short','AC=1;AF=0.250,0.250;AN=4'),('af-short','AC=1,1;AF=0.250;AN=4'),('af-bad','AC=1,1;AF=0.250,NaN;AN=4'),('unknown-info','X=1')]:
  fields=last.split('\t');fields[7]=info;reject(name,base+'\t'.join(fields)+'\n')
 bad=last.rsplit('\t',1)[0]+'\t0/3'
 reject('filtered-late-bad',base+bad+'\n',['-sn','s000','-select-type','INDEL'])
 reject('remove-closed',base,['-sn','s000','--remove-unused-alternates'])
 assert not list(O.glob('.gatk-rust-vcf-*.tmp'))
 report['guards']=guards;(O/'results.json').write_text(json.dumps(report,indent=2)+'\n');print('PASS',sum(not c['removal_diagnostic'] for c in cases),'retained-ALT comparisons',sum(c['removal_diagnostic'] for c in cases),'original-only removal diagnostics',len(guards),'guards')
