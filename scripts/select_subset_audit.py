#!/usr/bin/env python3
"""Actual SelectVariants sample-subset CLI audit; synthetic inputs only."""
import argparse, concurrent.futures, hashlib, json, pathlib, subprocess
from lifted_limit import same_as_gatk
R=pathlib.Path(__file__).resolve().parents[1]
p=argparse.ArgumentParser();p.add_argument('--out',type=pathlib.Path,required=True);p.add_argument('--reuse',type=pathlib.Path);p.add_argument('--oracle-only',action='store_true');a=p.parse_args();O=a.out.resolve();O.mkdir(parents=True,exist_ok=False)
J=R/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar';digest=hashlib.sha256(J.read_bytes()).hexdigest();assert digest==json.loads((R/'docs/upstream-lock.json').read_text())['local_jar_sha256']
E=R/'target/debug/gatkrs';flags=['-OVI','false','--add-output-vcf-command-line','false']
h='##fileformat=VCFv4.2\n##contig=<ID=chr1,length=1000>\n'+''.join(f'##INFO=<ID={k},Number={n},Type={t},Description="{k}">\n' for k,n,t in [('AC','A','Integer'),('AF','A','Float'),('AN','1','Integer'),('DP','1','Integer')])+ '##FORMAT=<ID=GT,Number=1,Type=String,Description="GT">\n##FORMAT=<ID=DP,Number=1,Type=Integer,Description="DP">\n'
rows=[('0/0:10','0/1:12','1/1:18'),('./.:10','0/1:12','1/1:18'),('0/.:10','0/1:12','1/1:18'),('1|0:.','0/1:12','1/1:18'),('1/0:0','./.:.','0/0:0'),('1/.:.','./.:.','0/0:.'),('.|.:.','./.:.','./.:.'),('0/1','1/1:7','0/0:5')]
inputs={}
for count in (2,3):
 for info in (True,False):
  name=f'n{count}-info{info}';v=O/(name+'.vcf');v.write_text(h+'#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t'+'\t'.join('abc'[:count])+'\n'+''.join(f'chr1\t{i+1}\tv{i}\tA\tC\t30\tPASS\t'+('AC=3;AF=0.500;AN=6;DP=40' if info else '.')+'\tGT:DP\t'+'\t'.join(gs[:count])+'\n' for i,gs in enumerate(rows)));inputs[name]=v
v=O/'n3-gtonly.vcf'
v.write_text(h+'#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ta\tb\tc\n'+''.join(f'chr1\t{i+1}\tv{i}\tA\tG\t30\tPASS\t'+['AC=3','AF=0.500','AN=6','DP=40'][i%4]+'\tGT\t'+'\t'.join(g.split(':')[0] for g in gs)+'\n' for i,gs in enumerate(rows)))
inputs['n3-gtonly']=v
profiles=[('a',['-sn','a']),('b',['--sample-name','b']),('original',['-sn','a','--keep-original-ac','--keep-original-dp']),('false',['-sn','a','--keep-original-ac','false','--keep-original-dp','false'])]
profiles += [('ac-only',['-sn','a','--keep-original-ac']),('dp-only',['-sn','b','--keep-original-dp']),('type',['-sn','a','-select-type','SNP']),('exclude',['-sn','a','-select-type','INDEL'])]
prior=json.loads((a.reuse/'results.json').read_text()) if a.reuse else None
if prior:assert prior['jar_sha256']==digest
def data(p):return [s for s in p.read_text().splitlines() if not s.startswith('##')]
def job(item):
 label,(name,args)=item;key=label+'-'+name;v=inputs[label];sha=hashlib.sha256(v.read_bytes()).hexdigest()
 if prior:
  old=next(c for c in prior['cases'] if c['case']==key);assert old['input_sha256']==sha and old['args']==args;code,expected=old['original_exit'],old['original']; expected_header=old['original_header']
 else:
  dest=O/(key+'.java.vcf');q=subprocess.run(['java','-XX:-UsePerfData','-Xmx512m','-jar',str(J),'SelectVariants','-V',str(v),'-O',str(dest),*flags,*args],capture_output=True,text=True,timeout=120);(O/(key+'.stderr')).write_text(q.stderr);code=q.returncode;expected=data(dest) if code==0 else []; expected_header=sorted(x for x in dest.read_text().splitlines() if x.startswith('##')) if code==0 else []
 dest=O/(key+'.rust.vcf');q=subprocess.run([str(E),'SelectVariants','-V',str(v),'-O',str(dest),*flags,*args],env={'PATH':''},capture_output=True,text=True);actual=data(dest) if q.returncode==0 else []; actual_header=sorted(x for x in dest.read_text().splitlines() if x.startswith('##')) if q.returncode==0 else []
 return dict(case=key,args=args,input_sha256=sha,original_exit=code,original=expected,original_header=expected_header,rust_exit=q.returncode,rust=actual,error=q.stderr.strip(),match=q.returncode==code==0 and actual==expected and actual_header==expected_header)
jobs=[(k,x) for k in inputs for x in profiles]+[(k,('reverse',['-sn','c','-sn','a'])) for k in inputs if k.startswith('n3')]
with concurrent.futures.ThreadPoolExecutor(max_workers=3) as pool:cases=list(pool.map(job,jobs))
report=dict(jar_sha256=digest,cases=cases);(O/'results.json').write_text(json.dumps(report,indent=2)+'\n');print([(c['case'],c['original_exit'],c['match']) for c in cases],flush=True)
if not a.oracle_only:assert all(c['match'] for c in cases)

if not a.oracle_only:
 guards=[]
 def snapshot():return {str(p):hashlib.sha256(p.read_bytes()).hexdigest() for p in O.iterdir() if p.is_file()}
 def reject(name, text, args=None):
  source=O/(name+'.vcf');source.write_text(text)
  for existing in (False,True):
   dest=O/(name+f'-{existing}.out.vcf')
   if existing:dest.write_text('preserve\n')
   before=snapshot();q=subprocess.run([str(E),'SelectVariants','-V',str(source),'-O',str(dest),*flags,*(args if args is not None else ['-sn','a'])],env={'PATH':''},capture_output=True,text=True)
   if q.returncode==0:same_as_gatk(J,q.args,dest)
   else:assert before==snapshot(),(name,q.stderr)
   guards.append(dict(case=name,existing=existing,exit=q.returncode,error=q.stderr.strip()))
 base=inputs['n3-infoTrue'].read_text();last=base.splitlines()[-1]
 mutations={
  'multiallelic':last.replace('\tC\t','\tC,G\t'),
  'indel':last.replace('\tC\t','\tAT\t'),
  'nonref':last.replace('\tC\t','\t<NON_REF>\t'),
  'bad-unselected-gt':last.rsplit('\t',1)[0]+'\t0/9:5',
  'bad-unselected-dp':last.rsplit('\t',1)[0]+'\t0/0:bad',
  'unknown-info':last.replace('AC=3;','X=1;AC=3;'),
  'duplicate-info':last.replace('AC=3;','AC=3;AC=3;'),
  'bad-af':last.replace('AF=0.500','AF=NaN'),
  'bad-format':last.replace('GT:DP','GT:AD'),
  'haploid':last.rsplit('\t',1)[0]+'\t1:5',
 }
 for name,row in mutations.items():reject(name,base+row+'\n')
 reject('filtered-bad-row',base+mutations['bad-unselected-gt']+'\n',['-sn','a','-select-type','INDEL'])
 reject('unknown-header',base.replace('##FORMAT=<ID=DP','##FORMAT=<ID=AD'))
 reject('wrong-schema',base.replace('ID=AC,Number=A','ID=AC,Number=1'))
 for name,args in [('missing-sample',['-sn','z']),('all-samples',['-sn','a','-sn','b','-sn','c']),('sites-only',['-sn','a','--sites-only-vcf-output']),('bad-bool',['-sn','a','--keep-original-ac','maybe'])]:reject(name,base,args)
 source=inputs['n3-infoTrue'];before=snapshot();q=subprocess.run([str(E),'SelectVariants','-V',str(source),'-O',str(source),*flags,'-sn','a'],capture_output=True);assert q.returncode!=0 and snapshot()==before;guards.append(dict(case='alias',exit=q.returncode))
 assert not list(O.glob('.gatk-rust-vcf-*.tmp'))
 report['guards']=guards;(O/'results.json').write_text(json.dumps(report,indent=2)+'\n');print('PASS',len(cases),'complete row/header comparisons',len(guards),'guards')
