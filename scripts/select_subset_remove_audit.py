#!/usr/bin/env python3
"""Actual unused-ALT removal CLI differential with bounded fully called genotypes."""
import argparse,concurrent.futures,hashlib,json,pathlib,subprocess
R=pathlib.Path(__file__).resolve().parents[1];p=argparse.ArgumentParser();p.add_argument('--out',type=pathlib.Path,required=True);p.add_argument('--reuse',type=pathlib.Path);p.add_argument('--oracle-only',action='store_true');a=p.parse_args();O=a.out.resolve();O.mkdir(parents=True,exist_ok=False)
J=R/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar';sha=hashlib.sha256(J.read_bytes()).hexdigest();assert sha==json.loads((R/'docs/upstream-lock.json').read_text())['local_jar_sha256'];E=R/'target/debug/gatk-rust';flags=['-OVI','false','--add-output-vcf-command-line','false']
h='##fileformat=VCFv4.2\n##contig=<ID=chr1,length=1000>\n'+''.join(f'##INFO=<ID={k},Number={n},Type={t},Description="{k}">\n' for k,n,t in [('AC','A','Integer'),('AF','A','Float'),('AN','1','Integer'),('DP','1','Integer')])+''.join(f'##FORMAT=<ID={k},Number={n},Type={t},Description="{k}">\n' for k,n,t in [('GT','1','String'),('AD','R','Integer'),('DP','1','Integer'),('GQ','1','Integer'),('PL','G','Integer')])
inputs={}
for label,keys,alt,reverse in [('full',['GT','AD','DP','GQ','PL'],'C,G',False),('swap',['GT','PL','DP','AD','GQ'],'G,C',True),('no-pl',['GT','AD','DP','GQ'],'C,G',False),('no-gq',['GT','PL','AD','DP'],'C,G',False),('gt-only',['GT'],'C,G',False)]:
 lines=[h.rstrip(),'#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t'+('C\tB\tA' if reverse else 'A\tB\tC')]
 for i,gt in enumerate(['0/0','0/1','0/2','1/1','1/2','2/2','2|0','1/0','0/0']):
  samples=[]
  for j,g in enumerate([gt,'0/0' if i%2==0 else '1/2','2/2']):
   d=dict(GT=g,AD='3,5,7',DP=str(10+j),GQ='73',PL=['60,40,20,30,10,0','10,10,10,10,10,10','100,0,200,300,400,500'][i%3]);samples.append(':'.join(d[k] for k in keys))
  if reverse:samples.reverse()
  lines.append(f'chr1\t{i+1}\tr{i}\tA\t{alt}\t30\tPASS\tAC=1,4;AF=0.167,0.667;AN=6;DP=40\t'+':'.join(keys)+'\t'+'\t'.join(samples))
 v=O/(label+'.vcf');v.write_text('\n'.join(lines)+'\n');inputs[label]=v
v=O/'noinfo.vcf';v.write_text(inputs['full'].read_text().replace('AC=1,4;AF=0.167,0.667;AN=6;DP=40','.'));inputs['noinfo']=v
v=O/'biallelic.vcf';xs=[]
for line in inputs['full'].read_text().splitlines():
 if line.startswith('#'):xs.append(line);continue
 cols=line.split('\t');cols[4]='C';cols[7]='AC=1;AF=0.167;AN=6;DP=40'
 for i in range(9,len(cols)):
  gt,ad,dp,gq,pl=cols[i].split(':');cols[i]=':'.join([gt.replace('2','1'),','.join(ad.split(',')[:2]),dp,gq,','.join(pl.split(',')[:3])])
 xs.append('\t'.join(cols))
v.write_text('\n'.join(xs)+'\n');inputs['biallelic']=v
profiles=[('A',['-sn','A','--remove-unused-alternates']),('BA',['-sn','B','-sn','A','--remove-unused-alternates','true']),('original',['-sn','A','--remove-unused-alternates','--keep-original-ac','--keep-original-dp']),('false',['-sn','A','--remove-unused-alternates','false'])]
prior=json.loads((a.reuse/'results.json').read_text()) if a.reuse else None
if prior:assert prior['jar_sha256']==sha
def read(p):
 xs=p.read_text().splitlines();return sorted(x for x in xs if x.startswith('##')),[x for x in xs if not x.startswith('##')]
def job(item):
 label,(name,args)=item;key=label+'-'+name;source=inputs[label];digest=hashlib.sha256(source.read_bytes()).hexdigest()
 if prior and any(c['case']==key for c in prior['cases']):
  old=next(c for c in prior['cases'] if c['case']==key);assert old['input_sha256']==digest and old['args']==args;code,header,expected=old['original_exit'],old['header'],old['original']
 else:
  dest=O/(key+'.java.vcf');q=subprocess.run(['java','-XX:-UsePerfData','-Xmx512m','-jar',str(J),'SelectVariants','-V',str(source),'-O',str(dest),*flags,*args],capture_output=True,text=True,timeout=120);code=q.returncode;(O/(key+'.stderr')).write_text(q.stderr);header,expected=read(dest) if code==0 else ([],[])
 dest=O/(key+'.rust.vcf');q=subprocess.run([str(E),'SelectVariants','-V',str(source),'-O',str(dest),*flags,*args],env={'PATH':''},capture_output=True,text=True);rh,actual=read(dest) if q.returncode==0 else ([],[])
 return dict(case=key,args=args,input_sha256=digest,original_exit=code,header=header,original=expected,rust_exit=q.returncode,rust=actual,error=q.stderr.strip(),match=code==q.returncode==0 and header==rh and expected==actual)
with concurrent.futures.ThreadPoolExecutor(max_workers=3) as pool:cases=list(pool.map(job,[(k,v) for k in inputs for v in profiles]+[('full',('select-snp',['-sn','A','--remove-unused-alternates','-select-type','SNP'])),('full',('restrict-biallelic',['-sn','A','--remove-unused-alternates','--restrict-alleles-to','BIALLELIC']))]))
report=dict(jar_sha256=sha,cases=cases);(O/'results.json').write_text(json.dumps(report,indent=2)+'\n');print([(c['case'],c['original_exit'],c['match']) for c in cases],flush=True)
if not a.oracle_only:assert all(c['match'] for c in cases)

if not a.oracle_only:
 guards=[]
 def snapshot():return {str(p):hashlib.sha256(p.read_bytes()).hexdigest() for p in O.iterdir() if p.is_file()}
 base=inputs['full'].read_text();last=base.splitlines()[-1]
 def reject(name,text,args=None):
  src=O/(name+'.vcf');src.write_text(text)
  for exists in (False,True):
   dest=O/(name+str(exists)+'.out.vcf')
   if exists:dest.write_text('preserve\n')
   before=snapshot();q=subprocess.run([str(E),'SelectVariants','-V',str(src),'-O',str(dest),*flags,*(args if args is not None else ['-sn','A','--remove-unused-alternates'])],env={'PATH':''},capture_output=True,text=True)
   assert q.returncode!=0 and snapshot()==before,(name,q.stderr)
   guards.append(dict(case=name,existing=exists,exit=q.returncode,error=q.stderr.strip()))
 for name,gt in [('nocall','./.'),('partial','0/.'),('bad-index','0/3')]:
  cols=last.split('\t');cols[9]=gt+':3,5,7:10:73:60,40,20,30,10,0';reject(name,base+'\t'.join(cols)+'\n')
 cols=last.split('\t');cols[-1]='0/0:3,5,7:10:73:1,2';bad='\t'.join(cols)
 reject('unselected-bad-pl',base+bad+'\n')
 reject('filtered-bad-pl',base+bad+'\n',['-sn','A','--remove-unused-alternates','-select-type','INDEL'])
 cols=last.split('\t');cols[4]='C,G,T';reject('third-alt',base+'\t'.join(cols)+'\n')
 cols=last.split('\t');cols[7]='AC=1;AF=0.250;AN=4';reject('bad-info-array',base+'\t'.join(cols)+'\n')
 ftbase=base.replace('#CHROM','##FORMAT=<ID=FT,Number=1,Type=String,Description="FT">\n#CHROM');cols=last.split('\t');cols[8]+=':FT'
 for i in range(9,len(cols)):cols[i]+=':PASS'
 reject('ft-combination',ftbase+'\t'.join(cols)+'\n')
 reject('duplicate-option',base,['-sn','A','--remove-unused-alternates','true','--remove-unused-alternates','false'])
 reject('invalid-option',base,['-sn','A','--remove-unused-alternates','maybe'])
 reject('without-subset',base,['--remove-unused-alternates'])
 assert not list(O.glob('.gatk-rust-vcf-*.tmp'))
 report['guards']=guards;(O/'results.json').write_text(json.dumps(report,indent=2)+'\n');print('PASS',len(cases),'complete header/row comparisons',len(guards),'guards')
