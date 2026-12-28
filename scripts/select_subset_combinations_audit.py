#!/usr/bin/env python3
"""Combined FT statistics, no-call conversion and unused-ALT removal differential."""
import argparse,concurrent.futures,hashlib,json,pathlib,subprocess
from lifted_limit import same_as_gatk
R=pathlib.Path(__file__).resolve().parents[1];p=argparse.ArgumentParser();p.add_argument('--out',type=pathlib.Path,required=True);p.add_argument('--reuse',type=pathlib.Path);p.add_argument('--oracle-only',action='store_true');a=p.parse_args();O=a.out.resolve();O.mkdir(parents=True,exist_ok=False)
J=R/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar';sha=hashlib.sha256(J.read_bytes()).hexdigest();assert sha==json.loads((R/'docs/upstream-lock.json').read_text())['local_jar_sha256'];E=R/'target/debug/gatkrs';flags=['-OVI','false','--add-output-vcf-command-line','false']
h='##fileformat=VCFv4.2\n##contig=<ID=chr1,length=1000>\n'+''.join(f'##INFO=<ID={k},Number={n},Type={t},Description="{k}">\n' for k,n,t in [('AC','A','Integer'),('AF','A','Float'),('AN','1','Integer'),('DP','1','Integer')])+''.join(f'##FORMAT=<ID={k},Number={n},Type={t},Description="{k}">\n' for k,n,t in [('GT','1','String'),('AD','R','Integer'),('DP','1','Integer'),('FT','1','String'),('GQ','1','Integer'),('PL','G','Integer')])
rows=[('0/1','LowGQ','0/2','PASS'),('0/2','LowGQ','0/1','PASS'),('1|2','LowGQ','0/0','PASS'),('0/1','LowGQ','0/2','LowDP'),('./.','LowGQ','0/0','PASS'),('0/.','LowGQ','./.','PASS'),('0/2','PASS','1/.','PASS'),('./.','PASS','./.','PASS'),('0|2','PASS','0/0','PASS'),('1/2','PASS','0/0','PASS'),('0/0','PASS','0/0','PASS'),('0/2','.','0/0','.'),('1/2','LowGQ','0/.','PASS')]
inputs={}
for label,reverse,noinfo,biallelic in [('full',False,False,False),('reverse',True,False,False),('noinfo',False,True,False),('biallelic',False,False,True)]:
 lines=[h.rstrip(),'#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t'+('C\tB\tA' if reverse else 'A\tB\tC')]
 for i,(ag,af,bg,bf) in enumerate(rows):
  ad='3,5,7';pl='60,40,20,30,10,0';alt='C,G';info='AC=1,4;AF=0.167,0.667;AN=6;DP=99'
  if biallelic:
   ag=ag.replace('2','1');bg=bg.replace('2','1');ad='3,5';pl='60,40,20';alt='C';info='AC=3;AF=0.500;AN=6;DP=99'
  samples=[f'{ag}:{ad}:17:{af}:73:{pl}',f'{bg}:{ad}:5:{bf}:40:{pl}',f'0/0:{ad}:20:PASS:20:{pl}']
  if reverse:samples.reverse()
  lines.append(f'chr1\t{i+1}\tr{i}\tA\t{alt}\t30\tPASS\t'+('.' if noinfo else info)+'\tGT:AD:DP:FT:GQ:PL\t'+'\t'.join(samples))
 v=O/(label+'.vcf');v.write_text('\n'.join(lines)+'\n');inputs[label]=v
for label in ['missing','no-ft','gt-only','swapped-alt']:
 xs=[]
 for line in inputs['full'].read_text().splitlines():
  if line.startswith('#'):xs.append(line);continue
  c=line.split('\t');keys=c[8].split(':')
  if label=='swapped-alt':c[4]='G,C'
  for i in range(9,len(c)):
   d=dict(zip(keys,c[i].split(':')))
   if label=='missing':
    for key in (['AD','PL'] if int(c[1])%2 else ['DP','GQ']):d[key]='.'
   if label=='gt-only':d={'GT':d['GT']}
   if label=='no-ft':d.pop('FT')
   c[i]=':'.join(d.values())
  if label=='gt-only':c[8]='GT'
  if label=='no-ft':c[8]=':'.join(k for k in keys if k!='FT')
  xs.append('\t'.join(c))
 v=O/(label+'.vcf');v.write_text('\n'.join(xs)+'\n');inputs[label]=v
profiles=[]
for name,opts in [('keep',[]),('convert',['--set-filtered-gt-to-nocall']),('remove',['--remove-unused-alternates']),('both',['--remove-unused-alternates','--set-filtered-gt-to-nocall'])]:
 for suffix,selection in [('AB',['-sn','A','-sn','B']),('A',['-sn','A'])]:profiles.append((name+'-'+suffix,selection+opts))
profiles.append(('both-original',['-sn','B','-sn','A','--set-filtered-gt-to-nocall','--remove-unused-alternates','--keep-original-ac','--keep-original-dp']))
prior=json.loads((a.reuse/'results.json').read_text()) if a.reuse else None
if prior:assert prior['jar_sha256']==sha
def read(p):
 xs=p.read_text().splitlines();return sorted(x for x in xs if x.startswith('##')),[x for x in xs if not x.startswith('##')]
def job(item):
 label,(name,args)=item;key=label+'-'+name;path=inputs[label];digest=hashlib.sha256(path.read_bytes()).hexdigest()
 if prior and any(c['case']==key for c in prior['cases']):
  c=next(c for c in prior['cases'] if c['case']==key);assert c['input_sha256']==digest and c['args']==args;code,header,expected=c['original_exit'],c['header'],c['original']
 else:
  dest=O/(key+'.java.vcf');q=subprocess.run(['java','-XX:-UsePerfData','-Xmx512m','-jar',str(J),'SelectVariants','-V',str(path),'-O',str(dest),*flags,*args],capture_output=True,text=True,timeout=120);(O/(key+'.stderr')).write_text(q.stderr);code=q.returncode;header,expected=read(dest) if code==0 else ([],[])
 dest=O/(key+'.rust.vcf');q=subprocess.run([str(E),'SelectVariants','-V',str(path),'-O',str(dest),*flags,*args],env={'PATH':''},capture_output=True,text=True);rh,actual=read(dest) if q.returncode==0 else ([],[])
 return dict(case=key,args=args,input_sha256=digest,original_exit=code,header=header,original=expected,rust_exit=q.returncode,rust=actual,error=q.stderr.strip(),match=code==q.returncode==0 and header==rh and expected==actual)
with concurrent.futures.ThreadPoolExecutor(max_workers=3) as pool:cases=list(pool.map(job,[(k,v) for k in inputs for v in profiles]))
report=dict(jar_sha256=sha,cases=cases);(O/'results.json').write_text(json.dumps(report,indent=2)+'\n');print([(c['case'],c['original_exit'],c['match']) for c in cases],flush=True)
if not a.oracle_only:assert all(c['match'] for c in cases)

if not a.oracle_only:
 guards=[]
 base=inputs['full'].read_text();last=base.splitlines()[-1];opts=['-sn','A','--set-filtered-gt-to-nocall','--remove-unused-alternates']
 def snapshot():return {str(p):hashlib.sha256(p.read_bytes()).hexdigest() for p in O.iterdir() if p.is_file()}
 def reject(name,text,args=None):
  src=O/(name+'.vcf');src.write_text(text)
  for exists in (False,True):
   dest=O/(name+str(exists)+'.out.vcf')
   if exists:dest.write_text('preserve\n')
   before=snapshot();q=subprocess.run([str(E),'SelectVariants','-V',str(src),'-O',str(dest),*flags,*(opts if args is None else args)],env={'PATH':''},capture_output=True,text=True)
   if q.returncode==0:same_as_gatk(J,q.args,dest)
   else:assert snapshot()==before,(name,q.stderr)
   guards.append(dict(case=name,existing=exists,exit=q.returncode,error=q.stderr.strip()))
 for name,gt in [('bad-index','0/3'),('haploid','1'),('unknown-allele','0/*')]:
  c=last.split('\t');c[9]=gt+':3,5,7:17:LowGQ:73:60,40,20,30,10,0';reject(name,base+'\t'.join(c)+'\n')
 for name,alt in [('third-alt','C,G,T'),('star','C,*'),('complex-indel','CC,AT'),('symbolic','C,<NON_REF>'),('missing-alt','.'),('duplicate-alt','C,C')]:
  c=last.split('\t');c[4]=alt;reject(name,base+'\t'.join(c)+'\n')
 for name,value in [('bad-pl','0/0:3,5,7:20:PASS:20:1,2'),('bad-ad','0/0:3,.:20:PASS:20:60,40,20,30,10,0'),('bad-ft','0/0:3,5,7:20:PASS;LowGQ:20:60,40,20,30,10,0')]:
  c=last.split('\t');c[-1]=value;reject(name,base+'\t'.join(c)+'\n')
 c=last.split('\t');c[-1]='0/0:3,5,7:20:PASS:20:bad';reject('hidden-late-error',base+'\t'.join(c)+'\n',opts+['-select-type','INDEL'])
 reject('unknown-header',base.replace('ID=PL,Number=G','ID=XX,Number=G'))
 reject('no-subset',base,['--set-filtered-gt-to-nocall','--remove-unused-alternates'])
 reject('sites-only',base,opts+['--sites-only-vcf-output'])
 reject('nonvariant-exclusion',base,opts+['--exclude-non-variants'])
 assert not list(O.glob('.gatk-rust-vcf-*.tmp'))
 report['guards']=guards;(O/'results.json').write_text(json.dumps(report,indent=2)+'\n');print('PASS',len(cases),'complete header/row comparisons',len(guards),'guards')
