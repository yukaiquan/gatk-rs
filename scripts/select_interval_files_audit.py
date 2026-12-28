#!/usr/bin/env python3
"""SelectVariants BED/interval_list subtraction and interval-mode INFO headers."""
import argparse,concurrent.futures,gzip,hashlib,json,pathlib,shutil,subprocess
from bam_fixtures import bgzf
from lifted_limit import same_as_gatk
R=pathlib.Path(__file__).resolve().parents[1];p=argparse.ArgumentParser();p.add_argument('--out',type=pathlib.Path,required=True);p.add_argument('--reuse',type=pathlib.Path);a=p.parse_args();O=a.out.resolve();O.mkdir(parents=True,exist_ok=False)
E=R/'target/debug/gatkrs';J=R/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar';sha=hashlib.sha256(J.read_bytes()).hexdigest();assert sha==json.loads((R/'docs/upstream-lock.json').read_text())['local_jar_sha256'];java=['java','-XX:-UsePerfData','-Xmx512m','-jar',str(J)];flags=['-OVI','false','--add-output-vcf-command-line','false']
def run(engine,args):return subprocess.run(([str(E)] if engine=='rust' else java)+args,env={'PATH':''} if engine=='rust' else None,capture_output=True,text=True,timeout=120)
def checked(q):assert q.returncode==0,q.stderr
base='##fileformat=VCFv4.2\n##contig=<ID=chr1,length=100>\n##contig=<ID=chr2,length=100>\n'
h=base+''.join(f'##FORMAT=<ID={k},Number={n},Type={t},Description="{k}">\n' for k,n,t in [('GT','1','String'),('AD','R','Integer'),('DP','1','Integer'),('FT','1','String'),('GQ','1','Integer'),('PL','G','Integer')])+'#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tA\tB\tC\n'
rows=[]
for chrom in ['chr1','chr2']:
 for pos in [1,9,10,10,11,20,30,99,100]:
  rows.append(f'{chrom}\t{pos}\tr{len(rows)}\tA\tC,G\t30\tPASS\t.\tGT:AD:DP:FT:GQ:PL\t0/1:3,5,7:17:LowGQ:73:60,40,20,30,10,0\t0/2:3,5,7:5:PASS:40:60,40,20,30,10,0\t0/0:3,5,7:20:PASS:20:60,40,20,30,10,0')
texts={'subset':h+'\n'.join(rows)+'\n','sites':base+'##INFO=<ID=END,Number=1,Type=Integer,Description="Stop">\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n'+'\n'.join(['chr1\t1\ts0\tA\tC\t30\tPASS\t.','chr1\t10\tdel\tACG\tA\t30\tPASS\t.','chr1\t20\tblock\tA\t<NON_REF>\t30\tPASS\tEND=30','chr1\t100\tlast\tA\tG\t30\tPASS\t.','chr2\t10\tother\tA\tG\t30\tPASS\t.'])+'\n'}
texts['custom-headers']=texts['sites'].replace('#CHROM', ''.join(f'##INFO=<ID={k},Number={n},Type={t},Description="custom">\n' for k,n,t in [('AC','A','Integer'),('AF','A','Float'),('AN','1','Integer'),('DP','1','Integer')])+'#CHROM')
inputs={}
for label,text in texts.items():
 for ext in ['.vcf','.vcf.gz']:
  source=O/(label+ext);source.write_bytes(bgzf(text.encode(),79) if ext.endswith('gz') else text.encode());checked(run('java',['IndexFeatureFile','-I',str(source)]));inputs[label,ext]=source
files={}
for name,text in [('include.bed','chr1\t9\t12\nchr1\t19\t31\n'),('include6.bed','chr1\t9\t12\ta\t0\t+\nchr1\t19\t31\tb\t0\t-\n'),('exclude.bed','chr1\t9\t10\nchr1\t20\t29\n'),('include.interval_list','@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:100\n@SQ\tSN:chr2\tLN:100\nchr1\t10\t12\t+\ta\nchr1\t20\t31\t-\tb\n'),('exclude.interval_list','@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:100\n@SQ\tSN:chr2\tLN:100\nchr1\t10\t10\t+\ta\nchr1\t21\t29\t+\tb\n')]:
 f=O/name;f.write_text(text);files[name]=str(f)
profiles=[('bed',['-L',files['include.bed']]),('bed6',['-L',files['include6.bed']]),('list',['-L',files['include.interval_list']]),('bed-subtract',['-L',files['include.bed'],'-XL',files['exclude.bed']]),('list-subtract',['--intervals',files['include.interval_list'],'--exclude-intervals',files['exclude.interval_list']]),('exclude-only',['-XL',files['exclude.bed']]),('mixed-union',['-L',files['include.bed'],'-L','chr2:10-10','-XL','chr1:11-11']),('cut-del',['-L','chr1:10-12','-XL','chr1:10-10']),('remove-del',['-L','chr1:1-30','-XL','chr1:10-12']),('cut-block',['-L','chr1:20-30','-XL','chr1:20-29'])]
opts=['-sn','A','-sn','B','--set-filtered-gt-to-nocall','--remove-unused-alternates']
def read(p):
 text=gzip.decompress(p.read_bytes()).decode() if p.name.endswith('.gz') else p.read_text();ls=text.splitlines();return sorted(s for s in ls if s.startswith('##')),[s for s in ls if not s.startswith('##')]
def job(job):
 label,ext,name,regions=job;source=inputs[label,ext];key=label+'-'+('gz' if ext.endswith('gz') else 'plain')+'-'+name;args=(opts if label=='subset' else [])+regions;outs=[]
 for engine in ['java','rust']:
  out=O/(key+'.'+engine+ext)
  if engine=='java' and a.reuse and (a.reuse/out.name).exists():
   assert (a.reuse/source.name).read_bytes()==source.read_bytes()
   for f in files.values():assert (a.reuse/pathlib.Path(f).name).read_bytes()==pathlib.Path(f).read_bytes()
   shutil.copyfile(a.reuse/out.name,out)
  else:checked(run(engine,['SelectVariants','-V',str(source),'-O',str(out),*flags,*args]))
  outs.append(read(out))
 assert outs[0][1]==outs[1][1],(key,outs)
 assert outs[0][0]==outs[1][0],(key,outs)
 if ext.endswith('gz'):
  out=O/(key+'.rust'+ext);checked(run('rust',['IndexFeatureFile','-I',str(out)]));count=O/(key+'.count');checked(run('java',['CountVariants','-V',str(out),'-O',str(count)]));assert int(count.read_text())==len(outs[1][1])-1
 return dict(case=key,args=args,original_header=outs[0][0],rust_header=outs[1][0],rows=outs[1][1],data_match=True,header_match=outs[0][0]==outs[1][0],reindexed_original_readback=ext.endswith('gz'))
with concurrent.futures.ThreadPoolExecutor(max_workers=4) as pool:cases=list(pool.map(job,[(label,ext,name,regions) for label,ext in inputs for name,regions in profiles]))
report=dict(jar_sha256=sha,cases=cases);(O/'results.json').write_text(json.dumps(report,indent=2)+'\n');print('PASS',len(cases),'complete data comparisons;',sum(c['header_match'] for c in cases),'matching headers',flush=True)
guards=[]
def snapshot():return {str(p):hashlib.sha256(p.read_bytes()).hexdigest() for p in O.iterdir() if p.is_file()}
def reject(name,args):
 for exists in [False,True]:
  out=O/(name+str(exists)+'.out.vcf.gz')
  if exists:out.write_bytes(b'previous')
  before=snapshot();q=run('rust',['SelectVariants','-V',str(inputs['subset','.vcf.gz']),'-O',str(out),*flags,*opts,*args])
  if q.returncode==0:same_as_gatk(J,q.args,out)
  else:assert snapshot()==before,(name,q.stderr)
  guards.append(dict(case=name,existing=exists,exit=q.returncode,error=q.stderr.strip()))
for name,text,ext in [('negative','chr1\t-1\t5\n','.bed'),('empty-range','chr1\t5\t5\n','.bed'),('unknown','missing\t0\t1\n','.bed'),('beyond','chr1\t99\t101\n','.bed'),('extra-columns','chr1\t0\t1\ta\t0\t+\textra\n','.bed'),('bad-list','@SQ\tSN:chr1\tLN:100\nchr1\t0\t1\t+\ta\n','.interval_list')]:
 path=O/(name+ext);path.write_text(text)
 reject(name,['-L',str(path)])
 reject('excluded-'+name,['-L','chr1','-XL',str(path)])
reject('absent-file',['-L',str(O/'missing.bed')]);reject('unsupported-padding',['-L',files['include.bed'],'-ip','1'])
# A malformed late record outside all selected ranges must still fail.
bad=O/'bad-outside.vcf.gz';bad.write_bytes(bgzf((texts['subset']+rows[-1].rsplit('\t',1)[0]+'\t0/9:3,5,7:20:PASS:20:60,40,20,30,10,0\n').encode(),79));shutil.copyfile(str(inputs['subset','.vcf.gz'])+'.tbi',str(bad)+'.tbi');inputs['subset','.vcf.gz']=bad;reject('bad-outside',['-L',files['include.bed'],'-XL',files['exclude.bed']])
assert not list(O.glob('.gatk-rust-vcf-*.tmp'));report['guards']=guards;(O/'results.json').write_text(json.dumps(report,indent=2)+'\n');print('PASS',len(guards),'failure checks',flush=True)
