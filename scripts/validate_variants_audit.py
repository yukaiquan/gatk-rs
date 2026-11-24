#!/usr/bin/env python3
"""Pinned ValidateVariants ALLELES/CHR_COUNTS CLI contracts on synthetic local VCF."""
import argparse,concurrent.futures,gzip,hashlib,json,pathlib,subprocess
from bam_fixtures import bgzf
R=pathlib.Path(__file__).resolve().parents[1];p=argparse.ArgumentParser();p.add_argument('--out',type=pathlib.Path,required=True);p.add_argument('--oracle-only',action='store_true');p.add_argument('--reuse',type=pathlib.Path);a=p.parse_args();O=a.out.resolve();O.mkdir(parents=True,exist_ok=False)
E=R/'target/debug/gatk-rust';J=R/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar';sha=hashlib.sha256(J.read_bytes()).hexdigest();assert sha==json.loads((R/'docs/upstream-lock.json').read_text())['local_jar_sha256'];java=['java','-XX:-UsePerfData','-Xmx512m','-jar',str(J)];flags=['-Xtype','REF','-Xtype','IDS']
h='##fileformat=VCFv4.2\n##contig=<ID=chr1,length=1000>\n##FILTER=<ID=LowQ,Description="filter">\n'+''.join(f'##INFO=<ID={k},Number={n},Type={t},Description="{k}">\n' for k,n,t in [('AC','A','Integer'),('AF','A','Float'),('AN','1','Integer')])+''.join(f'##FORMAT=<ID={k},Number={n},Type={t},Description="{k}">\n' for k,n,t in [('GT','1','String'),('FT','1','String')])+'#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tA\tB\n'
def row(alt='C',info='AC=1;AN=4;AF=0.250',ag='0/1',bg='0/0',ft='PASS',site='PASS',ref='A'):
 return f'chr1\t10\tx\t{ref}\t{alt}\t30\t{site}\t{info}\tGT:FT\t{ag}:{ft}\t{bg}:PASS\n'
cases=[('valid',row(),[]),('wrong-ac',row(info='AC=2;AN=4;AF=0.250'),[]),('wrong-an',row(info='AC=1;AN=3;AF=0.250'),[]),('af-value-not-count',row(info='AC=1;AN=4;AF=0.999'),[]),('unused-alt',row(ag='0/0',info='AC=0;AN=4;AF=0.00'),[]),('partial',row(ag='1/.',info='AC=1;AN=3;AF=0.333'),[]),('all-missing',row(ag='./.',bg='./.',info='AC=0;AN=0'),[]),('missing-info',row(info='.'),[]),('filtered-gt',row(ft='LowQ',info='AC=0;AN=2;AF=0.00'),[]),('filtered-gt-wrong-count',row(ft='LowQ'),[]),('two-alt',row(alt='C,G',ag='1|2',info='AC=1,1;AN=4;AF=0.25,0.25'),[]),('ac-cardinality',row(alt='C,G',ag='1/2',info='AC=1;AN=4'),[]),('af-cardinality',row(alt='C,G',ag='1/2',info='AC=1,1;AN=4;AF=0.5'),[]),('insertion',row(alt='AT'),[]),('deletion',row(ref='AT',alt='A'),[]),('ref-only',row(alt='.',ag='0/0',info='AN=4'),[]),('site-filtered',row(site='LowQ',info='AC=9;AN=4'),[]),('skip-site-filtered',row(site='LowQ',info='AC=9;AN=4'),['--do-not-validate-filtered-records']),('exclude-alleles',row(ag='0/0',info='AC=0;AN=4'),['-Xtype','ALLELES']),('exclude-counts',row(info='AC=9;AN=4'),['-Xtype','CHR_COUNTS']),('late-wrong',row()+row(info='AC=9;AN=4').replace('\t10\t','\t11\t'),[])]
site_header=h.split('#CHROM')[0]+'#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n'
cases += [('site-only',site_header+'\t'.join(row(info='AC=99;AN=99;AF=0.1').strip().split('\t')[:8])+'\n',[]),('header-only',h,[]),('annotated',row().replace('GT:FT','GT:FT:DP:AD:GQ:PL').replace('0/1:PASS','0/1:PASS:17:8,9:30:40,0,50').replace('0/0:PASS','0/0:PASS:5:5,0:20:0,20,40'),[])]
prior=json.loads((a.reuse/'results.json').read_text()) if a.reuse else None

def job(item):
 name,rows,args=item;source=O/(name+'.vcf');source.write_text(rows if rows.startswith('##') else h+rows);digest=hashlib.sha256(source.read_bytes()).hexdigest();cmd=['ValidateVariants','-V',str(source),*flags,*args]
 if prior and any(c['case']==name for c in prior['cases']):
  c=next(c for c in prior['cases'] if c['case']==name);assert c['input_sha256']==digest and c['args']==args;code,stdout,stderr=c['original_exit'],c['original_stdout'],c['original_stderr']
 else:
  q=subprocess.run([*java,*cmd],capture_output=True,text=True,timeout=120);code,stdout,stderr=q.returncode,q.stdout,q.stderr
 before=source.read_bytes()
 q=subprocess.run([str(E),*cmd],env={'PATH':''},capture_output=True,text=True,timeout=120)
 category=next((k for k in ['ALLELES','CHR_COUNTS'] if 'type '+k+':' in stderr),None)
 assert source.read_bytes()==before
 return dict(case=name,args=args,input_sha256=digest,original_exit=code,original_stdout=stdout,original_stderr=stderr,rust_exit=q.returncode,rust_stdout=q.stdout,rust_stderr=q.stderr,exit_match=code==q.returncode,stdout_match=stdout==q.stdout,category=category,category_match=category is None or category+' validation failed' in q.stderr,input_unchanged=True)
with concurrent.futures.ThreadPoolExecutor(max_workers=4) as pool:results=list(pool.map(job,cases))
report=dict(jar_sha256=sha,cases=results);(O/'results.json').write_text(json.dumps(report,indent=2)+'\n');print([(c['case'],c['original_exit'],c['rust_exit'],c['original_stdout']) for c in results],flush=True)
if not a.oracle_only:assert all(c['exit_match'] and c['stdout_match'] and c['category_match'] for c in results)

if not a.oracle_only:
 def call(engine,args):return subprocess.run(([str(E)] if engine=='rust' else java)+args,env={'PATH':''} if engine=='rust' else None,capture_output=True,text=True,timeout=120)
 def good(q):assert q.returncode==0,q.stderr
 compressed=[]
 for name in ['valid','wrong-ac','partial','two-alt']:
  plain=O/(name+'.vcf');gz=O/(name+'.vcf.gz');gz.write_bytes(bgzf(plain.read_bytes(),71));good(call('rust',['IndexFeatureFile','-I',str(gz)]))
  cmd=['ValidateVariants','-V',str(gz),*flags];before=gz.read_bytes();j=call('java',cmd);r=call('rust',cmd);assert j.returncode==r.returncode and j.stdout==r.stdout=='' and gz.read_bytes()==before
  compressed.append(dict(case=name,exit=r.returncode,stdout_empty=True,unchanged=True))
 # Actual downstream chain: subset/recount/rewrite ALT -> compressed index -> validation.
 source=O/'cohort.vcf';source.write_text(h+row(alt='C,G',ag='0/1',bg='0/2',info='AC=1,1;AN=4;AF=0.25,0.25'))
 output=O/'selected.vcf.gz';good(call('rust',['SelectVariants','-V',str(source),'-O',str(output),'-sn','A','--remove-unused-alternates','-OVI','false','--add-output-vcf-command-line','false']));good(call('rust',['IndexFeatureFile','-I',str(output)]))
 before=output.read_bytes()
 for engine in ['rust','java']:good(call(engine,['ValidateVariants','-V',str(output),*flags]))
 assert output.read_bytes()==before
 report['compressed']=compressed;report['pipeline']=dict(rust_select_index_validate=True,original_validates_same_product=True,decoded_output=gzip.decompress(before).decode())
 guards=[]
 def snapshot():return {str(p):hashlib.sha256(p.read_bytes()).hexdigest() for p in O.iterdir() if p.is_file()}
 for name,args in [('no-exclusions',[]),('only-ref',['-Xtype','REF']),('all',['-Xtype','ALL']),('nothing-enabled',flags+['-Xtype','ALLELES','-Xtype','CHR_COUNTS']),('reference',flags+['-R','absent.fa']),('dbsnp',flags+['--dbsnp','absent.vcf']),('gvcf',flags+['--validate-GVCF','true']),('intervals',flags+['-L','chr1']),('warn',flags+['--warn-on-errors','true'])]:
  before=snapshot();q=call('rust',['ValidateVariants','-V',str(O/'valid.vcf'),*args]);assert q.returncode!=0 and snapshot()==before;guards.append(dict(case=name,exit=q.returncode))
 sentinel=O/'sentinel.vcf';sentinel.write_text('previous\n');before=snapshot();q=call('rust',['ValidateVariants','-V',str(O/'valid.vcf'),*flags,'-O',str(sentinel)]);assert q.returncode!=0 and snapshot()==before;guards.append(dict(case='output-option-refused',exit=q.returncode))
 for name,body in [('symbolic',row(alt='<NON_REF>')),('star',row(alt='*')),('three-alt',row(alt='C,G,T')),('haploid',row(ag='1')),('bad-gt',row(ag='0/9')),('bad-ft',row(ft='0'))]:
  path=O/(name+'.vcf');path.write_text(h+body);before=snapshot();q=call('rust',['ValidateVariants','-V',str(path),*flags]);assert q.returncode!=0 and snapshot()==before;guards.append(dict(case=name,exit=q.returncode))
 for name in ['missing-index','bad-index','late-crc']:
  path=O/(name+'.vcf.gz');path.write_bytes(bgzf((h+row()).encode(),71))
  if name!='missing-index':good(call('rust',['IndexFeatureFile','-I',str(path)]))
  if name=='bad-index':pathlib.Path(str(path)+'.tbi').write_bytes(b'broken')
  if name=='late-crc':
   b=bytearray(path.read_bytes());at=0;offsets=[]
   while at<len(b):offsets.append(at);at+=int.from_bytes(b[at+16:at+18],'little')+1
   b[offsets[-1]-8]^=1;path.write_bytes(b)
  before=snapshot();q=call('rust',['ValidateVariants','-V',str(path),*flags]);assert q.returncode!=0 and snapshot()==before;guards.append(dict(case=name,exit=q.returncode))
 report['guards']=guards;(O/'results.json').write_text(json.dumps(report,indent=2)+'\n');print('PASS compressed',len(compressed),'pipeline and guards',len(guards),flush=True)
