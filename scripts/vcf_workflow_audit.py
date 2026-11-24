#!/usr/bin/env python3
"""Exact ordered-header and data/TSV oracle for the local Rust workflow."""
import argparse,concurrent.futures,gzip,hashlib,json,pathlib,subprocess,sys,shutil
from bam_fixtures import bgzf
R=pathlib.Path(__file__).resolve().parents[1];p=argparse.ArgumentParser();p.add_argument('--out',type=pathlib.Path,required=True);p.add_argument('--reuse',type=pathlib.Path);a=p.parse_args();O=a.out.resolve();O.mkdir(parents=True,exist_ok=False)
E=R/'target/debug/gatk-rust';J=R/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar';sha=hashlib.sha256(J.read_bytes()).hexdigest();assert sha==json.loads((R/'docs/upstream-lock.json').read_text())['local_jar_sha256'];java=['java','-XX:-UsePerfData','-Xmx512m','-jar',str(J)]
meta=['##source=synthetic-workflow','##contig=<ID=chr2,length=100>','##contig=<ID=chr1,length=100>','##FILTER=<ID=LowQ,Description="low">']+[f'##INFO=<ID={k},Number={n},Type={t},Description="{k}">' for k,n,t in [('AN','1','Integer'),('AC','A','Integer')]]+[f'##FORMAT=<ID={k},Number={n},Type={t},Description="{k}">' for k,n,t in [('GT','1','String'),('PL','G','Integer'),('AD','R','Integer'),('DP','1','Integer'),('GQ','1','Integer')]]
columns='#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tz\ta\tm\n'
rows=''
for chrom,pos,alt,filt in [('chr2',10,'C,G','PASS'),('chr2',20,'C','PASS'),('chr1',10,'C,G','PASS'),('chr1',30,'C,G','LowQ')]:
 samples=['1/2:20,5,5:30:40:80,40,40,40,0,80','0/1:12,8,0:20:30:30,0,40,50,60,80','0/0:10,0,0:10:20:0,20,40,60,80,100'] if ',' in alt else ['0/1:20,10:30:40:40,0,80','0/1:12,8:20:30:30,0,40','0/0:10,0:10:20:0,20,40']
 rows+=f'{chrom}\t{pos}\trs{pos}\tA\t{alt}\t30\t{filt}\t.\tGT:AD:DP:GQ:PL\t'+'\t'.join(samples)+'\n'
inputs=[]
for order in ['mixed','reversed','grouped']:
 lines=meta if order=='mixed' else list(reversed(meta)) if order=='reversed' else sorted(meta)
 # Preserve deliberately non-lexical contig order in every fixture.
 lines=[l for l in lines if not l.startswith('##contig')];lines[1:1]=meta[1:3]
 for compressed in [False,True]:
  v=O/(order+('.vcf.gz' if compressed else '.vcf'));data=('##fileformat=VCFv4.2\n'+'\n'.join(lines)+'\n'+columns+rows).encode();v.write_bytes(bgzf(data,97) if compressed else data)
  q=subprocess.run(([str(E)] if compressed else java)+['IndexFeatureFile','-I',str(v)],capture_output=True,text=True);assert q.returncode==0,q.stderr
  inputs.append(v)
def call(args,original=False):
 q=subprocess.run((java if original else [str(E)])+args,capture_output=True,text=True,env=None if original else {'PATH':''},timeout=120);assert q.returncode==0,q.stderr;return q
profiles=[('overlap',['chr2:8-12','chr2:10-21','chr1:9-11'],False),('multi',['chr2:10-20','chr1:10-30'],True),('whole',[],False)]
def run(job):
 v,profile=job;name,intervals,show=profile;d=O/(v.name+'-'+name);d.mkdir();result=d/'rust'
 cmd=[sys.executable,str(R/'scripts/vcf_workflow.py'),'-V',str(v),'-O',str(result),'--sample','z','--sample','a']
 for interval in intervals:cmd+=['--interval',interval]
 if show:cmd+=['--show-filtered']
 q=subprocess.run(cmd,capture_output=True,text=True,env={'PATH':''},timeout=120);assert q.returncode==0,q.stderr
 original=d/'original.vcf.gz';table=d/'original.tsv'
 if a.reuse:
  assert (a.reuse/v.name).read_bytes()==v.read_bytes()
  prior=a.reuse/d.name
  shutil.copyfile(prior/'original.vcf.gz',original);shutil.copyfile(prior/'original.tsv',table)
 else:
  original=d/'original.vcf.gz';args=['SelectVariants','-V',str(v),'-O',str(original),'-sn','a','-sn','z','-OVI','false','--add-output-vcf-command-line','false']
  for interval in intervals:args+=['-L',interval]
  call(args,True);call(['IndexFeatureFile','-I',str(original)]);call(['ValidateVariants','-V',str(original),'-Xtype','REF','-Xtype','IDS'],True)
  table=d/'original.tsv';args=['VariantsToTable','-V',str(original),'-O',str(table)]
  for f in ['CHROM','POS','REF','ALT','FILTER','AC','AN','AF']:args+=['-F',f]
  for f in ['GT','DP','GQ']:args+=['-GF',f]
  args+=['-ASGF','AD','-SMA']
  if show:args+=['--show-filtered']
  call(args,True)
 left=gzip.decompress(original.read_bytes()).decode();right=gzip.decompress((result/'selected.vcf.gz').read_bytes()).decode();assert left==right,(v.name,name,left,right)
 assert table.read_bytes()==(result/'alleles.tsv').read_bytes()
 return dict(input=v.name,profile=name,ordered_vcf_equal=True,vcf=right,tsv=table.read_text())
with concurrent.futures.ThreadPoolExecutor(3) as ex:results=list(ex.map(run,[(v,p) for v in inputs for p in profiles]))
report=dict(jar_sha256=sha,cases=results);(O/'results.json').write_text(json.dumps(report,indent=2)+'\n');print('PASS',len(results),'exact ordered VCF and TSV chains',flush=True)
guards=[]
for name in ['bad-late-record','validation-unused-alt','preexisting-directory','missing-sample','bad-interval','missing-index']:
 d=O/('guard-'+name);d.mkdir();v=d/'input.vcf';text=inputs[0].read_text()
 if name=='bad-late-record':text+='chr1\tbad\t.\tA\tC\t.\tPASS\t.\tGT\t0/1\t0/0\t0/0\n'
 if name=='validation-unused-alt':text=text.replace('1/2:20,5,5','0/1:20,5,5')
 v.write_text(text);dest=d/'result'
 if name=='preexisting-directory':dest.mkdir();(dest/'sentinel').write_text('previous\n')
 if name in ['missing-index','bad-interval']:
  v=d/'input.vcf.gz';v.write_bytes(bgzf(text.encode(),97))
  if name=='bad-interval':call(['IndexFeatureFile','-I',str(v)])
 cmd=[sys.executable,str(R/'scripts/vcf_workflow.py'),'-V',str(v),'-O',str(dest),'--sample','unknown' if name=='missing-sample' else 'z','--sample','a']
 if name=='bad-interval':cmd+=['--interval','chr1:90-101']
 before={str(f.relative_to(d)):hashlib.sha256(f.read_bytes()).hexdigest() for f in d.rglob('*') if f.is_file()}
 q=subprocess.run(cmd,capture_output=True,text=True,env={'PATH':''},timeout=120)
 after={str(f.relative_to(d)):hashlib.sha256(f.read_bytes()).hexdigest() for f in d.rglob('*') if f.is_file()}
 if name=='bad-interval':assert 'interval exceeds contig length' in q.stderr,q.stderr
 if name=='validation-unused-alt':assert 'ValidateVariants exited' in q.stderr,q.stderr
 assert q.returncode!=0 and before==after and not list(d.glob('.result.stage-*')),(name,q.stderr)
 assert dest.exists()==(name=='preexisting-directory');guards.append(dict(case=name,exit=q.returncode,unchanged=True,staging_removed=True))
report['guards']=guards;(O/'results.json').write_text(json.dumps(report,indent=2)+'\n');print('PASS',len(guards),'workflow cleanup guards')
