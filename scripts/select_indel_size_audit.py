#!/usr/bin/env python3
"""Real CLI indel-size selection, synthetic-only oracle and publication guards."""
import argparse,pathlib,subprocess,json,hashlib,concurrent.futures,gzip
R=pathlib.Path(__file__).resolve().parents[1];p=argparse.ArgumentParser();p.add_argument('--out',type=pathlib.Path,required=True);p.add_argument('--oracle-only',action='store_true');p.add_argument('--reuse',type=pathlib.Path);a=p.parse_args();O=a.out.resolve();O.mkdir(parents=True,exist_ok=False);J=R/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar';assert hashlib.sha256(J.read_bytes()).hexdigest()==json.loads((R/'docs/upstream-lock.json').read_text())['local_jar_sha256'];EX=R/'target/debug/gatk-rust';flags=['-OVI','false','--add-output-vcf-command-line','false']
h='##fileformat=VCFv4.2\n##contig=<ID=chr1,length=1000>\n##FILTER=<ID=q,Description="synthetic">\n##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
alleles=[('A','C'),('AC','GT'),('A','.'),('A','AT'),('A','ATTT'),('AC','A'),('ACGT','A'),('A','AT,ATTT'),('A','C,AT'),('A','<DEL>'),('A','C,<DEL>'),('A','*,AT'),('AC','A,ACTTT'),('AC','<DEL>,ACT'),('A','*')]
inputs={}
for sampled in [False,True]:
 label='samples' if sampled else 'sites';v=O/(label+'.vcf');v.write_text(h+'#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO'+('\tFORMAT\ta\tb' if sampled else '')+'\n'+''.join(f'chr1\t{i*10+1}\tv{i}\t{r}\t{alt}\t30\t'+('q' if i==4 else 'PASS')+'\t.'+ ('\tGT\t0/0\t'+('0/0' if alt=='.' else '0/1') if sampled else '')+'\n' for i,(r,alt) in enumerate(alleles)));inputs[label]=v
profiles=[('default',[]),('min1',['--min-indel-size','1']),('min2',['--min-indel-size','2']),('max1',['--max-indel-size','1']),('range',['--min-indel-size','2','--max-indel-size','3']),('inverted',['--min-indel-size','3','--max-indel-size','1']),('negative-min',['--min-indel-size','-1']),('negative-max',['--max-indel-size','-1']),('combined',['--min-indel-size','1','--max-indel-size','2','-select-type','INDEL','--exclude-filtered'])]
def body(p):
 data=gzip.decompress(p.read_bytes()).decode() if p.name.endswith('.gz') else p.read_text();return [x for x in data.splitlines() if not x.startswith('#')]
def job(x):
 label,profile=x;name,args=profile;key=label+'-'+name;source=inputs[label];out=O/(key+'.original.vcf');cmd=['java','-XX:-UsePerfData','-Xmx512m','-jar',str(J),'SelectVariants','-V',str(source),'-O',str(out),*flags,*args]
 if a.reuse:
  prior=json.loads((a.reuse/'results.json').read_text());j=next(c for c in prior['cases'] if c['case']==key);oracle=j['original'];code=j['original_exit']
 else:
  q=subprocess.run(cmd,capture_output=True,text=True,timeout=120);code=q.returncode;oracle=body(out) if code==0 else [];(O/(key+'.java.stderr')).write_text(q.stderr)
 results=[]
 for suffix in (['.vcf'] if a.oracle_only else ['.vcf','.vcf.gz']):
  dest=O/(key+'.rust'+suffix);q=subprocess.run([str(EX),'SelectVariants','-V',str(source),'-O',str(dest),*flags,*args],env={'PATH':''},capture_output=True,text=True);actual=body(dest) if q.returncode==0 else [];results.append({'suffix':suffix,'exit':q.returncode,'rows':actual,'error':q.stderr.strip(),'match':q.returncode==code and actual==oracle})
 return {'case':key,'args':args,'input_sha256':hashlib.sha256(source.read_bytes()).hexdigest(),'original_exit':code,'original':oracle,'rust':results}
with concurrent.futures.ThreadPoolExecutor(max_workers=3) as pool:cases=list(pool.map(job,[(l,p) for l in inputs for p in profiles]))
(O/'results.json').write_text(json.dumps({'cases':cases},indent=2)+'\n');print([(c['case'],c['original_exit'],c['rust'][0]['exit'],c['rust'][0]['match']) for c in cases],flush=True)
if not a.oracle_only:
 assert all(r['match'] for c in cases for r in c['rust']),[c for c in cases if not all(r['match'] for r in c['rust'])]
if not a.oracle_only:
 guards=[];source=inputs['sites']
 def snapshot():return {str(p):hashlib.sha256(p.read_bytes()).hexdigest() for p in O.iterdir() if p.is_file()}
 def reject(name,src,dest,args):
  before=snapshot();q=subprocess.run([str(EX),'SelectVariants','-V',str(src),'-O',str(dest),*flags,*args],env={'PATH':''},capture_output=True,text=True);assert q.returncode!=0 and snapshot()==before,(name,q.returncode,q.stderr);guards.append({'case':name,'exit':q.returncode,'error':q.stderr.strip(),'unchanged_files':True})
 for i,args in enumerate([['--min-indel-size','2147483648'],['--max-indel-size','-2147483649'],['--min-indel-size','1','--min-indel-size','2'],['--max-indel-size','x'],['--min-indel-size'],['--min-indel-size','1','--select','DP > 1']]):
  dest=O/f'invalid-{i}.vcf';dest.write_text('preserve\n');reject('invalid-'+str(i),source,dest,args)
 bad=O/'late-bad.vcf';bad.write_text(source.read_text()+'chr1\t-1\tbad\tA\tAT\t30\tPASS\t.\n')
 for suffix in ['.vcf','.vcf.gz']:
  for existing in [False,True]:
   dest=O/f'late-{existing}{suffix}'
   if existing:dest.write_text('preserve\n')
   reject('late-'+str(existing)+suffix,bad,dest,['--min-indel-size','1'])
 reject('same-path',source,source,['--max-indel-size','2'])
 dest=O/'sidecar.vcf';dest.write_text('preserve\n');pathlib.Path(str(dest)+'.tbi').write_text('index\n');reject('sidecar',source,dest,['--max-indel-size','2'])
 # Existing destination replacement is the established CLI behavior, unlike the caller examples.
 dest=O/'replace.vcf';dest.write_text('old\n');q=subprocess.run([str(EX),'SelectVariants','-V',str(source),'-O',str(dest),*flags,'--min-indel-size','1'],env={'PATH':''},capture_output=True);assert q.returncode==0 and body(dest)==next(c['original'] for c in cases if c['case']=='sites-min1')
 assert not list(O.glob('.gatk-rust-vcf-*.tmp'))
 for c in cases:
  for r in c['rust']:
   dest=O/(c['case']+'.rust'+r['suffix']);text=gzip.decompress(dest.read_bytes()).decode() if r['suffix'].endswith('.gz') else dest.read_text();assert [x for x in text.splitlines() if x.startswith('#')]==[x for x in inputs[c['case'].split('-')[0]].read_text().splitlines() if x.startswith('#')]
 (O/'results.json').write_text(json.dumps({'jar_sha256':hashlib.sha256(J.read_bytes()).hexdigest(),'cases':cases,'guards':guards,'existing_output_replaced_on_success':True,'headers_preserved':True},indent=2)+'\n');print('PASS',sum(len(c['rust']) for c in cases),'CLI comparisons',len(guards),'guards')
