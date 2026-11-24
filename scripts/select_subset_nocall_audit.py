#!/usr/bin/env python3
"""Original filtered-GT-to-no-call conversion, separate from retained FT mode."""
import argparse,concurrent.futures,hashlib,json,pathlib,subprocess
R=pathlib.Path(__file__).resolve().parents[1];p=argparse.ArgumentParser();p.add_argument('--out',type=pathlib.Path,required=True);p.add_argument('--reuse',type=pathlib.Path);p.add_argument('--oracle-only',action='store_true');a=p.parse_args();O=a.out.resolve();O.mkdir(parents=True,exist_ok=False)
J=R/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar';sha=hashlib.sha256(J.read_bytes()).hexdigest();assert sha==json.loads((R/'docs/upstream-lock.json').read_text())['local_jar_sha256'];E=R/'target/debug/gatk-rust';flags=['-OVI','false','--add-output-vcf-command-line','false']
h='##fileformat=VCFv4.2\n##contig=<ID=chr1,length=1000>\n'+''.join(f'##INFO=<ID={k},Number={n},Type={t},Description="{k}">\n' for k,n,t in [('AC','A','Integer'),('AF','A','Float'),('AN','1','Integer'),('DP','1','Integer')])+''.join(f'##FORMAT=<ID={k},Number={n},Type={t},Description="{k}">\n' for k,n,t in [('GT','1','String'),('DP','1','Integer'),('FT','1','String'),('AD','R','Integer'),('GQ','1','Integer'),('PL','G','Integer')])
rows=[['0|1:17:LowGQ','0/0:5:PASS','1/1:20:Other'],['.|1:17:LowGQ','./.:5:.','1/1:20:PASS'],['0/1:17:LowGQ','0/0:5:PASS','1/1:20:Other'],['0/1:17:LowGQ','0/0:.:.','1/1:20:Other'],['0/1:17:LowGQ','0/0:0:.','1/1:20:Other'],['./.:17:LowGQ','0/.:5:PASS','1/1:20:PASS'],['0/1:17:LowGQ','./.:5:.','1/1:20:PASS'],['0/1:17:LowGQ','0/0:5:LowDP','1/1:20:PASS'],['1|0:17:PASS','1/.:5:.','1/1:20:Other'],['0/1:17:LowGQ;LowDP','0/0:5:PASS','1/1:20:Other'],['0/1:17:LowDP;LowGQ','0/0:5:PASS','1/1:20:Other'],['0/1:17','0/0','1/1:20:Other']]
inputs={}
for name,full,reverse,noinfo in [('minimal',False,False,False),('full',True,False,False),('reversed',True,True,False),('noinfo',False,False,True)]:
 lines=[h.rstrip(),'#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t'+('C\tB\tA' if reverse else 'A\tB\tC')]
 for i,gs in enumerate(rows):
  values=[]
  for j,g in enumerate(gs):
   parts=g.split(':');d=dict(zip(['GT','DP','FT'],parts))
   if full:
    d.update(AD='8,9' if j==0 else '.',GQ='100' if j==0 else '20',PL='30,10,20' if j==0 else '.')
   keys=['GT','PL','FT','AD','DP','GQ'] if full else ['GT','DP','FT']
   vs=[d.get(k,'.') for k in keys]
   while vs[-1]=='.':vs.pop()
   values.append(':'.join(vs))
  if reverse:values.reverse()
  lines.append(f'chr1\t{i+1}\tr{i}\tA\tC\t30\tPASS\t'+('.' if noinfo else 'AC=3;AF=0.500;AN=6;DP=99')+'\t'+':'.join(keys)+'\t'+'\t'.join(values))
 v=O/(name+'.vcf');v.write_text('\n'.join(lines)+'\n');inputs[name]=v
v=O/'two.vcf';v.write_text('\n'.join('\t'.join(line.split('\t')[:-1]) if not line.startswith('##') else line for line in inputs['minimal'].read_text().splitlines())+'\n');inputs['two']=v
v=O/'standard-ft.vcf';v.write_text(inputs['minimal'].read_text().replace('ID=FT,Number=1','ID=FT,Number=.'));inputs['standard-ft']=v
profiles=[('AB',['-sn','A','-sn','B']),('BA',['-sn','B','-sn','A']),('B',['-sn','B']),('A',['-sn','A']),('original',['-sn','A','-sn','B','--keep-original-ac','--keep-original-dp'])]
profiles=[(name,args+['--set-filtered-gt-to-nocall']) for name,args in profiles]+[('false',['-sn','A','-sn','B','--set-filtered-gt-to-nocall','false'])]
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
with concurrent.futures.ThreadPoolExecutor(max_workers=3) as pool:cases=list(pool.map(job,[(k,v) for k in inputs for v in profiles if k!='two' or v[0] in ('A','B')]))
report=dict(jar_sha256=sha,cases=cases);(O/'results.json').write_text(json.dumps(report,indent=2)+'\n');print([(c['case'],c['original_exit'],c['match']) for c in cases],flush=True)
if not a.oracle_only:assert all(c['match'] for c in cases)

if not a.oracle_only:
 guards=[]
 def snapshot():return {str(p):hashlib.sha256(p.read_bytes()).hexdigest() for p in O.iterdir() if p.is_file()}
 base=inputs['minimal'].read_text();last=base.splitlines()[-1]
 def reject(name,text,args=None):
  src=O/(name+'.vcf');src.write_text(text)
  for exists in (False,True):
   dest=O/(name+str(exists)+'.out.vcf')
   if exists:dest.write_text('preserve\n')
   before=snapshot();q=subprocess.run([str(E),'SelectVariants','-V',str(src),'-O',str(dest),*flags,*(args or ['-sn','A','--set-filtered-gt-to-nocall'])],env={'PATH':''},capture_output=True,text=True)
   assert q.returncode!=0 and snapshot()==before,(name,q.stderr)
   guards.append(dict(case=name,existing=exists,exit=q.returncode,error=q.stderr.strip()))
 for name,ft in [('duplicate-ft','LowGQ;LowGQ'),('mixed-pass','PASS;LowGQ'),('mixed-dot','.;LowGQ'),('empty-label','LowGQ;'),('bad-label','Low,GQ')]:reject(name,base+last.rsplit('\t',1)[0]+'\t0/0:5:'+ft+'\n')
 reject('bad-filtered-dp',base+last.rsplit('\t',1)[0]+'\t0/1:bad:LowGQ\n')
 reject('bad-filtered-gt',base+last.rsplit('\t',1)[0]+'\t0/9:5:LowGQ\n')
 bad=last.rsplit('\t',1)[0]+'\t0/9:5:LowGQ'
 reject('hidden-bad-row',base+bad+'\n',['-sn','A','-select-type','INDEL','--set-filtered-gt-to-nocall'])
 reject('wrong-ft-schema',base.replace('ID=FT,Number=1,Type=String','ID=FT,Number=1,Type=Integer'))
 reject('undeclared-ft',base.replace('##FORMAT=<ID=FT,Number=1,Type=String,Description="FT">\n',''))
 fields=last.split('\t');fields[4]='C,G';fields[7]='.';fields[9]='0/2:17:LowGQ';reject('multiallelic-ft',base+'\t'.join(fields)+'\n')
 reject('nocall-plus-removal',base,['-sn','A','--set-filtered-gt-to-nocall','--remove-unused-alternates'])
 reject('no-subset',base,['--set-filtered-gt-to-nocall'])
 reject('bad-boolean',base,['-sn','A','--set-filtered-gt-to-nocall','maybe'])
 reject('duplicate-option',base,['-sn','A','--set-filtered-gt-to-nocall','--set-filtered-gt-to-nocall'])
 diagnostics=[]
 for name,alt in [('star','*'),('no-alt','.')]:
  fields=last.split('\t');fields[4]=alt;fields[7]='.';fields[9:]=['0/0:17:LowGQ','0/0:5:PASS','./.:.:.']
  text=h+'#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tA\tB\tC\n'+'\t'.join(fields)+'\n'
  src=O/(name+'-oracle.vcf');src.write_text(text);dest=O/(name+'-oracle.java.vcf')
  q=subprocess.run(['java','-XX:-UsePerfData','-Xmx512m','-jar',str(J),'SelectVariants','-V',str(src),'-O',str(dest),*flags,'-sn','A','-sn','B','--set-filtered-gt-to-nocall'],capture_output=True,text=True,timeout=120)
  assert q.returncode==0,q.stderr
  diagnostics.append(dict(case=name,original_exit=q.returncode,original=read(dest)[1],scope='Original-only; Rust explicitly rejects this allele shape'))
  reject(name,text)
 report['diagnostics']=diagnostics
 assert not list(O.glob('.gatk-rust-vcf-*.tmp'))
 report['guards']=guards;(O/'results.json').write_text(json.dumps(report,indent=2)+'\n');print('PASS',len(cases),'full header/row comparisons',len(guards),'guards')
