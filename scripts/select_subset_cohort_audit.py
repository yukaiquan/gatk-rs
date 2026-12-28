#!/usr/bin/env python3
"""Larger bounded sample subsets: real original CLI, synthetic VCF only."""
import shutil,argparse,concurrent.futures,hashlib,json,pathlib,subprocess
from lifted_limit import same_as_gatk
R=pathlib.Path(__file__).resolve().parents[1];p=argparse.ArgumentParser();p.add_argument('--out',type=pathlib.Path,required=True);p.add_argument('--reuse',type=pathlib.Path);p.add_argument('--oracle-only',action='store_true');a=p.parse_args();O=a.out.resolve();O.mkdir(parents=True,exist_ok=False)
J=R/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar';sha=hashlib.sha256(J.read_bytes()).hexdigest();assert sha==json.loads((R/'docs/upstream-lock.json').read_text())['local_jar_sha256'];E=R/'target/debug/gatkrs';flags=['-OVI','false','--add-output-vcf-command-line','false']
h='##fileformat=VCFv4.2\n##contig=<ID=chr1,length=100000>\n'+''.join(f'##INFO=<ID={k},Number={n},Type={t},Description="{k}">\n' for k,n,t in [('AC','A','Integer'),('AF','A','Float'),('AN','1','Integer'),('DP','1','Integer')])+''.join(f'##FORMAT=<ID={k},Number={n},Type={t},Description="{k}">\n' for k,n,t in [('GT','1','String'),('AD','R','Integer'),('DP','1','Integer'),('GQ','1','Integer'),('PL','G','Integer')])
jobs=[]
def source(name,n,reverse=False,exhaustive=False):
 names=[f's{i:03}' for i in range(n)];order=list(reversed(range(n))) if reverse else list(range(n));path=O/(name+'.vcf')
 with path.open('w') as f:
  f.write(h+'#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t'+'\t'.join(names[i] for i in order)+'\n')
  if exhaustive:
   row=0
   for an in range(255):
    for ac in range(an+1):
     row+=1;alleles=['1']*ac+['0']*(an-ac)+['.']*(254-an);gs=['/'.join(alleles[i:i+2]) for i in range(0,254,2)]+['0/1']
     f.write(f'chr1\t{row}\tr{row}\tA\tC\t30\tPASS\t.\tGT\t'+'\t'.join(gs[i] for i in order)+'\n')
  else:
   for row in range(12):
    gs=[]
    for i in range(n):
     gt=['0/0','0/1','1/1','./.','0/.','1|0'][(i+row)%6]
     values=[gt, '10,0' if (i+row)%3 else '.',str(i%11) if (i+row)%4 else '.', str((i+row)%105) if i%3 else '.', '40,10,30' if (i+row)%5 else '.']
     if row==0:values=['0/1' if i==0 else '0/0','.','.','.','.']
     if row==1:values=['./.','.','.','.','.']
     while values[-1]=='.':values.pop()
     gs.append(':'.join(values))
    f.write(f'chr1\t{row+1}\tr{row}\tA\tC\t30\tPASS\tAC=3;AF=0.500;AN=6;DP=40\tGT:AD:DP:GQ:PL\t'+'\t'.join(gs[i] for i in order)+'\n')
 return path,names
for n in [4,5,9,16,64,128]:
 for rev in [False,True]:
  name=f'n{n}-reverse{rev}';v,names=source(name,n,rev)
  chosen=names[:-1];args=sum((['-sn',name] for name in (list(reversed(chosen)) if rev else chosen)),[])+['--keep-original-ac','--keep-original-dp']
  jobs.append((name,v,args))
for name,label,chosen in [
 ('sorted-input-reverse-args','n128-reverseFalse',list(reversed(range(127)))),
 ('reverse-input-sorted-args','n128-reverseTrue',list(range(127))),
 ('sparse','n128-reverseTrue',[100,3,82,40,17]),
 ('single','n128-reverseTrue',[99]),
]:jobs.append((name,O/(label+'.vcf'),sum((['-sn',f's{i:03}'] for i in chosen),[])))
v,names=source('all-af',128,exhaustive=True);jobs.append(('all-af',v,sum((['-sn',s] for s in names[:-1]),[])))
prior=json.loads((a.reuse/'results.json').read_text()) if a.reuse else None
if prior:assert prior['jar_sha256']==sha
def read(path):
 header=[];lines=[]
 for line in path.read_text().splitlines():
  (header if line.startswith('##') else lines).append(line)
 return sorted(header),lines

def job(item):
 name,source,args=item;digest=hashlib.sha256(source.read_bytes()).hexdigest();original=O/(name+'.java.vcf')
 if prior and any(c['case']==name for c in prior['cases']):
  c=next(c for c in prior['cases'] if c['case']==name);assert c['input_sha256']==digest and c['args']==args;original=a.reuse/(name+'.java.vcf');assert hashlib.sha256(original.read_bytes()).hexdigest()==c['original_file_sha256'];code=c['original_exit'];copy=O/(name+'.java.vcf');shutil.copyfile(original,copy);original=copy
 else:
  q=subprocess.run(['java','-XX:-UsePerfData','-Xmx768m','-jar',str(J),'SelectVariants','-V',str(source),'-O',str(original),*flags,*args],capture_output=True,text=True,timeout=240);code=q.returncode;(O/(name+'.stderr')).write_text(q.stderr)
 header,expected=read(original) if code==0 else ([],[])
 dest=O/(name+'.rust.vcf');q=subprocess.run([str(E),'SelectVariants','-V',str(source),'-O',str(dest),*flags,*args],env={'PATH':''},capture_output=True,text=True,timeout=240);rh,actual=read(dest) if q.returncode==0 else ([],[])
 diffs=[dict(row=i,original=x,rust=y) for i,(x,y) in enumerate(zip(expected,actual)) if x!=y][:2]
 result=dict(case=name,args=args,input_sha256=digest,original_exit=code,original_file_sha256=hashlib.sha256(original.read_bytes()).hexdigest() if code==0 else None,rows=max(0,len(expected)-1),original_data_sha256=hashlib.sha256('\n'.join(expected).encode()).hexdigest(),rust_data_sha256=hashlib.sha256('\n'.join(actual).encode()).hexdigest(),rust_exit=q.returncode,error=q.stderr.strip(),match=code==q.returncode==0 and rh==header and actual==expected,first_differences=diffs)
 print(name,result['match'],result['rows'],flush=True);return result
with concurrent.futures.ThreadPoolExecutor(max_workers=2) as pool:cases=list(pool.map(job,jobs))
report=dict(jar_sha256=sha,cases=cases);(O/'results.json').write_text(json.dumps(report,indent=2)+'\n')
if not a.oracle_only:assert all(c['match'] for c in cases)

if not a.oracle_only:
 guards=[]
 def snapshot():return {str(p):hashlib.sha256(p.read_bytes()).hexdigest() for p in O.iterdir() if p.is_file()}
 def reject(name,text,args=None):
  src=O/(name+'.vcf');src.write_text(text)
  for exists in (False,True):
   dest=O/(name+str(exists)+'.out.vcf')
   if exists:dest.write_text('preserve\n')
   before=snapshot();q=subprocess.run([str(E),'SelectVariants','-V',str(src),'-O',str(dest),*flags,*(args if args is not None else ['-sn','s000'])],env={'PATH':''},capture_output=True,text=True)
   if q.returncode==0:same_as_gatk(J,q.args,dest)
   else:assert snapshot()==before,(name,q.stderr)
   guards.append(dict(case=name,existing=exists,exit=q.returncode,error=q.stderr.strip()))
 base=(O/'n128-reverseFalse.vcf').read_text();last=base.splitlines()[-1]
 extra,_=source('over-budget-input',129);reject('over-budget',extra.read_text())
 reject('all-selected',base,sum((['-sn',f's{i:03}'] for i in range(128)),[]))
 reject('duplicate-name',base.replace('\ts127\n','\ts000\n'))
 reject('unknown-name',base,['-sn','absent'])
 reject('late-multiallelic',base+last.replace('\tC\t','\tC,G\t')+'\n')
 reject('late-unknown-format',base+last.replace('GT:AD:DP:GQ:PL','GT:AD:DP:GQ:XX')+'\n')
 bad=last.rsplit('\t',1)[0]+'\t0/0:1,0:1:10:0,1'
 reject('unselected-bad-pl',base+bad+'\n')
 reject('filtered-bad-pl',base+bad+'\n',['-sn','s000','-select-type','INDEL'])
 fields=last.split('\t');fields[9]=fields[10]='0/1:1,1:2147483647:20:20,0,20';reject('depth-overflow',base+'\t'.join(fields)+'\n',['-sn','s000','-sn','s001'])
 reject('old-unsorted-no-subset',(O/'n128-reverseTrue.vcf').read_text(),[])
 assert not list(O.glob('.gatk-rust-vcf-*.tmp'))
 report['guards']=guards;(O/'results.json').write_text(json.dumps(report,indent=2)+'\n');print('PASS',len(cases),'CLI comparisons',sum(c['rows'] for c in cases),'rows',len(guards),'guards')
