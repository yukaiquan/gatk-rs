#!/usr/bin/env python3
"""Synthetic original CLI evidence for selected genotype FORMAT re-encoding."""
import argparse,concurrent.futures,hashlib,json,pathlib,subprocess
from lifted_limit import same_as_gatk
R=pathlib.Path(__file__).resolve().parents[1];p=argparse.ArgumentParser();p.add_argument('--out',type=pathlib.Path,required=True);p.add_argument('--reuse',type=pathlib.Path);p.add_argument('--oracle-only',action='store_true');a=p.parse_args();O=a.out.resolve();O.mkdir(parents=True,exist_ok=False)
J=R/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar';sha=hashlib.sha256(J.read_bytes()).hexdigest();assert sha==json.loads((R/'docs/upstream-lock.json').read_text())['local_jar_sha256'];E=R/'target/debug/gatkrs';flags=['-OVI','false','--add-output-vcf-command-line','false']
h='##fileformat=VCFv4.2\n##contig=<ID=chr1,length=1000>\n'+''.join(f'##INFO=<ID={k},Number={n},Type={t},Description="{k}">\n' for k,n,t in [('AC','A','Integer'),('AF','A','Float'),('AN','1','Integer'),('DP','1','Integer')])+''.join(f'##FORMAT=<ID={k},Number={n},Type={t},Description="{k}">\n' for k,n,t in [('GT','1','String'),('AD','R','Integer'),('DP','1','Integer'),('GQ','1','Integer'),('PL','G','Integer')])
rows=[
 ['0/1:2147483647,0:.:2147483647:2147483647,2147483646,0','1/0:0,2147483647:.:0:0,1,2147483647','0/0:0,0:.:1:1,0,1'],
 ['0/1:7,5:12:48:48,0,70','0/0:9,0:9:30:0,30,60','1/1:0,8:8:60:60,20,0'],
 ['0/0:10,0:10:100:0,100,200','./.:.:.:.:.','1|0:4,6:10:99:40,0,50'],
 ['0/.:5,0:5:0:10,20,30','./.:1,1:2:101:12,12,12','1/.:.:.:.:.'],
 ['0/1:.:.:.:.','0/1:5,6:11:2147483647:70,0,80','./.:.:.:.:.'],
 ['1|0:3,4:.:17:50,10,90','0/0:.:8:.:0,20,40','0/1:.:.:.:.'],
 ['./.:.:.:.:.','0/0:.:.:.:.','0/1:.:.:.:.'],
 ['0/1','0/0:1,0','1/1:0,1:1'],
 ['0/1:0,0:0:98:0,0,0','1/1:0,3:3:99:30,10,0','0/0:4,0:4:100:0,30,60'],
]
inputs={}
for name,keys in [('canonical',['GT','AD','DP','GQ','PL']),('reordered',['GT','PL','GQ','DP','AD']),('no-dp',['GT','AD','GQ','PL']),('only-pl',['GT','PL']),('only-ad',['GT','AD']),('only-gq',['GT','GQ'])]:
 lines=[h.rstrip(),'#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ta\tb\tc']
 for i,gs in enumerate(rows):
  gs2=[]
  for g in gs:
   d=dict(zip(['GT','AD','DP','GQ','PL'],g.split(':')));vs=[d.get(k,'.') for k in keys]
   while len(vs)>1 and vs[-1]=='.':vs.pop()
   gs2.append(':'.join(vs))
  lines.append(f'chr1\t{i+1}\tv{i}\tA\tC\t30\tPASS\tAC=3;AF=0.500;AN=6;DP=40\t'+':'.join(keys)+'\t'+'\t'.join(gs2))
 v=O/(name+'.vcf');v.write_text('\n'.join(lines)+'\n');inputs[name]=v
v=O/'two-samples.vcf';v.write_text('\n'.join('\t'.join(line.split('\t')[:-1]) if not line.startswith('##') else line for line in inputs['canonical'].read_text().splitlines())+'\n');inputs['two-samples']=v
profiles=[('a',['-sn','a']),('b',['-sn','b']),('reverse',['-sn','c','-sn','a']),('original',['-sn','b','-sn','a','--keep-original-ac','--keep-original-dp'])]
prior=json.loads((a.reuse/'results.json').read_text()) if a.reuse else None
if prior:assert prior['jar_sha256']==sha
def read(p):
 s=p.read_text().splitlines();return sorted(x for x in s if x.startswith('##')),[x for x in s if not x.startswith('##')]
def job(item):
 label,(name,args)=item;key=label+'-'+name;source=inputs[label];digest=hashlib.sha256(source.read_bytes()).hexdigest()
 if prior:
  old=next(x for x in prior['cases'] if x['case']==key);assert old['input_sha256']==digest and old['args']==args;code,header,expected=old['original_exit'],old['header'],old['original']
 else:
  dest=O/(key+'.java.vcf');q=subprocess.run(['java','-XX:-UsePerfData','-Xmx512m','-jar',str(J),'SelectVariants','-V',str(source),'-O',str(dest),*flags,*args],capture_output=True,text=True,timeout=120);(O/(key+'.stderr')).write_text(q.stderr);code=q.returncode;header,expected=read(dest) if code==0 else ([],[])
 dest=O/(key+'.rust.vcf');q=subprocess.run([str(E),'SelectVariants','-V',str(source),'-O',str(dest),*flags,*args],env={'PATH':''},capture_output=True,text=True);rh,actual=read(dest) if q.returncode==0 else ([],[])
 return dict(case=key,args=args,input_sha256=digest,original_exit=code,header=header,original=expected,rust_exit=q.returncode,rust=actual,error=q.stderr.strip(),match=q.returncode==code==0 and rh==header and actual==expected)
with concurrent.futures.ThreadPoolExecutor(max_workers=3) as pool:cases=list(pool.map(job,[(k,v) for k in inputs for v in profiles if k!='two-samples' or v[0] in ('a','b')]))
report=dict(jar_sha256=sha,cases=cases);(O/'results.json').write_text(json.dumps(report,indent=2)+'\n');print([(c['case'],c['original_exit'],c['match']) for c in cases],flush=True)
if not a.oracle_only:assert all(c['match'] for c in cases)

if not a.oracle_only:
 guards=[]
 def snapshot():return {str(p):hashlib.sha256(p.read_bytes()).hexdigest() for p in O.iterdir() if p.is_file()}
 base=inputs['canonical'].read_text();good=base.splitlines()[-1]
 def reject(name,text,args=None):
  source=O/(name+'.vcf');source.write_text(text)
  for exists in (False,True):
   dest=O/(name+str(exists)+'.out.vcf')
   if exists:dest.write_text('preserve\n')
   before=snapshot();q=subprocess.run([str(E),'SelectVariants','-V',str(source),'-O',str(dest),*flags,*(args or ['-sn','a'])],env={'PATH':''},capture_output=True,text=True)
   if q.returncode==0:same_as_gatk(J,q.args,dest)
   else:assert before==snapshot(),(name,q.stderr)
   guards.append(dict(case=name,existing=exists,exit=q.returncode,error=q.stderr.strip()))
 for name,value in [('ad-short','0/0:4:4:20:0,20,40'),('ad-long','0/0:4,0,0:4:20:0,20,40'),('ad-partial','0/0:4,.:4:20:0,20,40'),('ad-negative','0/0:-1,0:4:20:0,20,40'),('pl-short','0/0:4,0:4:20:0,20'),('pl-long','0/0:4,0:4:20:0,20,40,50'),('pl-partial','0/0:4,0:4:20:0,.,40'),('pl-negative','0/0:4,0:4:20:-1,20,40'),('pl-overflow','0/0:4,0:4:20:2147483648,20,40'),('gq-negative','0/0:4,0:4:-1:0,20,40'),('gq-float','0/0:4,0:4:20.5:0,20,40'),('gq-overflow','0/0:4,0:4:2147483648:0,20,40')]:
  bad=good.rsplit('\t',1)[0]+'\t'+value
  reject(name,base+bad+'\n')
 reject('filtered-late-bad',base+good.rsplit('\t',1)[0]+'\t0/9:4,0:4:20:0,20,40\n',['-sn','a','-select-type','INDEL'])
 for name,old,new in [('wrong-ad-schema','ID=AD,Number=R','ID=AD,Number=1'),('wrong-pl-schema','ID=PL,Number=G','ID=PL,Number=R'),('unknown-format','ID=PL,Number=G','ID=XX,Number=G'),('duplicate-format','GT:AD:DP:GQ:PL','GT:AD:DP:GQ:GQ')]:reject(name,base.replace(old,new))
 reject('late-multiallelic',base+good.replace('\tC\t','\tC,G\t')+'\n')
 assert not list(O.glob('.gatk-rust-vcf-*.tmp'))
 report['guards']=guards;(O/'results.json').write_text(json.dumps(report,indent=2)+'\n');print('PASS',len(cases),'full row/header comparisons',len(guards),'failure guards')
