#!/usr/bin/env python3
"""Pinned IDS validation with generated, non-biological known-site resources."""
import argparse,concurrent.futures,hashlib,json,pathlib,subprocess
from bam_fixtures import bgzf
R=pathlib.Path(__file__).resolve().parents[1];p=argparse.ArgumentParser();p.add_argument('--out',type=pathlib.Path,required=True);p.add_argument('--reuse',type=pathlib.Path);p.add_argument('--oracle-only',action='store_true');a=p.parse_args();O=a.out.resolve();O.mkdir(parents=True,exist_ok=False)
E=R/'target/debug/gatk-rust';J=R/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar';sha=hashlib.sha256(J.read_bytes()).hexdigest();assert sha==json.loads((R/'docs/upstream-lock.json').read_text())['local_jar_sha256'];java=['java','-XX:-UsePerfData','-Xmx512m','-jar',str(J)]
h='##fileformat=VCFv4.2\n##contig=<ID=chr1,length=100>\n##contig=<ID=chr2,length=100>\n##FILTER=<ID=LowQ,Description="low">\n##INFO=<ID=AC,Number=A,Type=Integer,Description="count">\n##INFO=<ID=AN,Number=1,Type=Integer,Description="count">\n##FORMAT=<ID=GT,Number=1,Type=String,Description="genotype">\n'
cols='#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO'
def row(id='rs1',pos=10,ref='A',alt='C',chrom='chr1',info='.',filt='PASS'):return f'{chrom}\t{pos}\t{id}\t{ref}\t{alt}\t30\t{filt}\t{info}\n'
# cases name, input rows, known rows, flags, shape
cases=[('match',row(),row(),[],''),('mismatch',row('rs2'),row(),[],''),('missing-id',row('.'),row(),[],''),('missing-resource-id',row(),row('.'),[],''),('absent-position',row(),row(pos=11),[],''),('custom-id',row('custom'),row(),[],''),('uppercase-id',row('RS1'),row(),[],''),('rs-prefix',row('rsCustom'),row(),[],''),('multiple-match',row('rs1;rs2'),row('rs1;rs2'),[],''),('multiple-partial',row('rs1;rs2'),row('rs1'),[],''),('multi-resource',row('rs1;rs2'),row('rs1')+row('rs2'),[],''),('mixed-custom',row('custom;rs1'),row(),[],''),('alleles-differ',row(),row(ref='T',alt='G'),[],''),('resource-filtered',row(),row(filt='LowQ'),[],''),('query-filtered',row('rs2',filt='LowQ'),row(),['--do-not-validate-filtered-records'],''),('excluded-ids',row('rs2'),row(),['-Xtype','IDS'],''),('resource-span',row(pos=11),row(ref='AAA',alt='A'),[],''),('query-span',row(ref='AAA',alt='A'),row(pos=12),[],''),('span-miss',row(pos=13),row(ref='AAA',alt='A'),[],''),('other-contig',row(chrom='chr2'),row(),[],''),('second-contig',row(chrom='chr2'),row(chrom='chr2'),[],''),('late-mismatch',row()+row('rs2',pos=11),row()+row(pos=11),[],''),('combined',row(info='AC=1;AN=2'),row(),[],'reference'),('combined-bad-ac',row(info='AC=2;AN=2'),row(),[],'reference'),('combined-bad-ref',row(ref='T',info='AC=1;AN=2'),row(),[],'reference'),('compressed-driving',row(),row(),[],'compressed'),('plain-known',row(),row(),[],'plain'),('missing-index',row(),row(),[],'missing-index'),('bad-index',row(),row(),[],'bad-index'),('empty-known',row(),'',[],''),('ids-only',row(),row(),['-Xtype','ALLELES','-Xtype','CHR_COUNTS'],''),('excluded-missing-index',row(),row(),['-Xtype','IDS'],'missing-index')]
cases += [('earlier-span',row(),row(pos=1,ref='A'*12,alt='A')+row('rs2',pos=9),[],''),('earlier-span-excludes-short',row('rs2'),row(pos=1,ref='A'*12,alt='A')+row('rs2',pos=9),[],''),('combined-compressed',row(info='AC=1;AN=2'),row(),[],'reference-compressed')]
prior=json.loads((a.reuse/'results.json').read_text()) if a.reuse else None
def call(args,original=False):return subprocess.run((java if original else [str(E)])+args,capture_output=True,text=True,env=None if original else {'PATH':''},timeout=120)
def run(item):
 name,query,known,flags,shape=item;d=O/name;d.mkdir();q=d/'input.vcf';q.write_text(h+cols+'\tFORMAT\tS\n'+''.join(l+'\tGT\t0/1\n' for l in query.splitlines()));k=d/('known.vcf' if shape=='plain' else 'known.vcf.gz');data=(h+cols+'\n'+known).encode();k.write_bytes(data if shape=='plain' else bgzf(data,97));index=call(['IndexFeatureFile','-I',str(k)],shape=='plain');assert index.returncode==0,index.stderr
 if shape=='missing-index':pathlib.Path(str(k)+'.tbi').unlink()
 if shape=='bad-index':pathlib.Path(str(k)+'.tbi').write_bytes(b'bad')
 if shape in ['compressed','reference-compressed']:
  q2=d/'input.vcf.gz';q2.write_bytes(bgzf(q.read_bytes(),97));q=q2;assert call(['IndexFeatureFile','-I',str(q)]).returncode==0
 opts=['-Xtype','REF']
 if shape in ['reference','reference-compressed']:
  f=d/'ref.fa';f.write_text('>chr1\n'+'A'*100+'\n>chr2\n'+'A'*100+'\n');(d/'ref.fa.fai').write_text('chr1\t100\t6\t100\t101\nchr2\t100\t113\t100\t101\n');(d/'ref.dict').write_text('@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:100\n@SQ\tSN:chr2\tLN:100\n');opts=['-R',str(f)]
 cmd=['ValidateVariants','-V',str(q),'--dbsnp',str(k),*opts,*flags]
 def snap():return {x.name:hashlib.sha256(x.read_bytes()).hexdigest() for x in d.iterdir() if x.is_file()}
 before=snap()
 if prior and name!='plain-known' and any(x['case']==name for x in prior['cases']):
  c=next(x for x in prior['cases'] if x['case']==name);assert c['hashes']==before;j=c['original']
 else:
  r=call(cmd,True);j=dict(exit=r.returncode,stdout=r.stdout,stderr=r.stderr)
 r=call(cmd);return dict(case=name,hashes=before,original=j,rust=dict(exit=r.returncode,stdout=r.stdout,stderr=r.stderr),match=j['exit']==r.returncode and j['stdout']==r.stdout=='',unchanged=before==snap())
with concurrent.futures.ThreadPoolExecutor(4) as ex:results=list(ex.map(run,cases))
(O/'results.json').write_text(json.dumps(dict(jar_sha256=sha,cases=results),indent=2)+'\n')
for x in results:print(x['case'],x['original']['exit'],x['rust']['exit'],[l for l in x['original']['stderr'].splitlines() if 'ERROR' in l or 'Exception' in l][-1:])
if not a.oracle_only:assert all(x['match'] and x['unchanged'] for x in results)

if not a.oracle_only:
 for c in results:
  if 'type IDS:' in c['original']['stderr']:assert 'IDS validation failed at ' in c['rust']['stderr']
 # Java-free select/index/REF+IDS+counts pipeline; original reads same product.
 d=O/'pipeline';d.mkdir();source=d/'cohort.vcf';source.write_text(h+cols+'\tFORMAT\tA\tB\n'+row(info='AC=1;AN=4').rstrip()+'\tGT\t0/1\t0/0\n')
 out=d/'selected.vcf.gz'
 for cmd in [['SelectVariants','-V',str(source),'-O',str(out),'-sn','A','-OVI','false','--add-output-vcf-command-line','false'],['IndexFeatureFile','-I',str(out)]]:
  q=call(cmd);assert q.returncode==0,q.stderr
 known=O/'combined-compressed/known.vcf.gz';ref=O/'combined-compressed/ref.fa'
 cmd=['ValidateVariants','-V',str(out),'-R',str(ref),'--dbsnp',str(known)]
 for original in [False,True]:
  q=call(cmd,original);assert q.returncode==0,q.stderr
 guards=[]
 for name in ['symbolic','end','samples','three-alt','late-outside','empty-id','late-crc','duplicate-resource','output','bad-dictionary']:
  d=O/('guard-'+name);d.mkdir();v=d/'query.vcf';v.write_text(h+cols+'\tFORMAT\tS\n'+row().rstrip()+'\tGT\t0/1\n');k=d/'known.vcf.gz';data=h+cols+'\n'+row()
  if name=='symbolic':data=h+cols+'\n'+row(alt='<NON_REF>')
  if name=='end':data=h+cols+'\n'+row(info='END=15')
  if name=='samples':data=h+cols+'\tFORMAT\tS\n'+row().rstrip()+'\tGT\t0/1\n'
  if name=='three-alt':data=h+cols+'\n'+row(alt='C,G,T')
  if name=='late-outside':data+=row(pos=101)
  if name=='empty-id':data=h+cols+'\n'+row('rs1;;rs2')
  if name=='bad-dictionary':data=data.replace('ID=chr1,length=100','ID=chr1,length=99')
  k.write_bytes(bgzf(data.encode(),97));q=call(['IndexFeatureFile','-I',str(k)]);assert q.returncode==0,q.stderr
  if name=='late-crc':
   b=bytearray(k.read_bytes());at=0;offsets=[]
   while at<len(b):offsets.append(at);at+=int.from_bytes(b[at+16:at+18],'little')+1
   b[offsets[-1]-8]^=1;k.write_bytes(b)
  extra=[]
  if name=='duplicate-resource':extra=['--dbsnp',str(k)]
  if name=='output':
   sentinel=d/'previous.vcf';sentinel.write_text('previous\n');extra=['-O',str(sentinel)]
  before={str(f):hashlib.sha256(f.read_bytes()).hexdigest() for f in d.iterdir()}
  q=call(['ValidateVariants','-V',str(v),'-Xtype','REF','--dbsnp',str(k),*extra]);after={str(f):hashlib.sha256(f.read_bytes()).hexdigest() for f in d.iterdir()};assert q.returncode!=0 and before==after,(name,q.stderr)
  guards.append(dict(case=name,exit=q.returncode,unchanged=True))
 report=json.loads((O/'results.json').read_text());report['guards']=guards;report['pipeline']='Rust SelectVariants -> BGZF -> native TBI -> REF/IDS/count validation; original accepts same product'
 (O/'results.json').write_text(json.dumps(report,indent=2)+'\n');print('PASS',len(results),'original comparisons,',len(guards),'guards and full pipeline')
