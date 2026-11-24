#!/usr/bin/env python3
"""Synthetic VariantsToTable AD split and ordinary export oracle."""
import argparse,concurrent.futures,hashlib,json,pathlib,subprocess
from bam_fixtures import bgzf
R=pathlib.Path(__file__).resolve().parents[1];p=argparse.ArgumentParser();p.add_argument('--out',type=pathlib.Path,required=True);p.add_argument('--reuse',type=pathlib.Path);p.add_argument('--oracle-only',action='store_true');a=p.parse_args();O=a.out.resolve();O.mkdir(parents=True,exist_ok=False)
E=R/'target/debug/gatk-rust';J=R/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar';sha=hashlib.sha256(J.read_bytes()).hexdigest();assert sha==json.loads((R/'docs/upstream-lock.json').read_text())['local_jar_sha256'];java=['java','-XX:-UsePerfData','-Xmx512m','-jar',str(J)]
h='##fileformat=VCFv4.2\n##contig=<ID=chr1,length=100>\n##FILTER=<ID=LowQ,Description="low">\n##INFO=<ID=AC,Number=A,Type=Integer,Description="count">\n##INFO=<ID=AN,Number=1,Type=Integer,Description="count">\n'+''.join(f'##FORMAT=<ID={k},Number={n},Type={t},Description="{k}">\n' for k,n,t in [('GT','1','String'),('AD','R','Integer'),('DP','1','Integer'),('GQ','1','Integer'),('PL','G','Integer')])+'#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tz\ta\n'
def row(alt='C,G',ad='10,4,6',filt='PASS',gt='1/2',second='0/1:8,3,0:11:20:0,10,20,30,40,50',pos=10):return f'chr1\t{pos}\trs1\tA\t{alt}\t30\t{filt}\tAC=2,1;AN=4\tGT:AD:DP:GQ:PL\t{gt}:{ad}:20:40:40,30,20,10,0,50\t{second}\n'
base=['-F','CHROM','-F','POS','-F','ALT','-F','FILTER','-GF','GT','-GF','DP','-ASGF','AD','-SMA']
cases=[('split',row(),base,''),('ordinary',row(),['-F','POS','-F','ALT','-GF','GT','-GF','AD','-GF','GQ'],''),('ordinary-split',row(),['-F','ALT','-GF','AD','-SMA'],''),('show-filtered',row()+row(filt='LowQ',pos=11),base+['--show-filtered'],''),('default-filter',row()+row(filt='LowQ',pos=11),base,''),('missing-ad',row(ad='.',second='0/1:.:11:.:.'),base,''),('missing-error',row(ad='.'),base+['--error-if-missing-data'],''),('phase',row(gt='1|2'),base,''),('partial',row(gt='1/.'),base,''),('order-repeat',row(),['-ASGF','AD','-F','ALT','-GF','AD','-GF','GT','-F','POS','-F','POS','-ASGF','AD','-SMA'],''),('only-ad',row(),['-ASGF','AD','-SMA'],''),('biallelic',row(alt='C',ad='10,4',gt='0/1',second='0/0:8,0:8:20:0,20,40'),base,''),('no-alt',row(alt='.',ad='20',gt='0/0',second='0/0:8:8:20:0'),base,''),('empty','',base,''),('compressed',row(),base,'bgzf'),('missing-standard',row(),['-F','POS','-F','MISSING','-GF','OTHER'],''),('missing-standard-error',row(),['-F','MISSING','--error-if-missing-data'],''),('reversed-samples',row(),base,'reverse'),('aliases',row(),['--fields','ALT','--genotype-fields','GT','--asGenotypeFieldsToTake','AD','--split-multi-allelic','true'],''),('late-bad-gt',row()+row(gt='7/8',pos=11),base,'')]
prior=json.loads((a.reuse/'results.json').read_text()) if a.reuse else None
def call(cmd,original=False):return subprocess.run((java if original else [str(E)])+cmd,capture_output=True,text=True,env=None if original else {'PATH':''},timeout=120)
def run(c):
 name,rows,opts,shape=c;d=O/name;d.mkdir();text=h+rows
 if shape=='reverse':text=h.replace('\tz\ta\n','\ta\tz\n')+''.join('\t'.join(l.split('\t')[:9]+l.split('\t')[9:][::-1])+'\n' for l in rows.splitlines())
 v=d/('input.vcf.gz' if shape=='bgzf' else 'input.vcf');v.write_bytes(bgzf(text.encode(),97) if shape=='bgzf' else text.encode())
 if shape=='bgzf':assert call(['IndexFeatureFile','-I',str(v)]).returncode==0
 digest=hashlib.sha256(v.read_bytes()).hexdigest()
 if prior:
  c=next(x for x in prior['cases'] if x['case']==name);assert c['input_sha256']==digest and c['args']==opts;j=c['original']
 else:
  out=d/'original.tsv';q=call(['VariantsToTable','-V',str(v),'-O',str(out),*opts],True);j=dict(exit=q.returncode,stdout=q.stdout,stderr=q.stderr,table=out.read_text() if out.exists() else None)
 out=d/'rust.tsv';q=call(['VariantsToTable','-V',str(v),'-O',str(out),*opts]);r=dict(exit=q.returncode,stdout=q.stdout,stderr=q.stderr,table=out.read_text() if out.exists() else None)
 matched=j['exit']==r['exit'] and j['stdout']==r['stdout'] and (j['exit']!=0 or j['table']==r['table'])
 return dict(case=name,args=opts,input_sha256=digest,original=j,rust=r,match=matched,failed_output_absent=r['exit']==0 or not out.exists())
with concurrent.futures.ThreadPoolExecutor(4) as ex:results=list(ex.map(run,cases))
(O/'results.json').write_text(json.dumps(dict(jar_sha256=sha,cases=results),indent=2)+'\n')
for x in results:print(x['case'],x['original']['exit'],x['rust']['exit'],repr(x['original']['table']))
if not a.oracle_only:assert all(x['match'] and x['failed_output_absent'] for x in results)

if not a.oracle_only:
 import gzip
 # Select -> indexed BGZF -> validate -> table, run both complete CLI chains.
 d=O/'pipeline';d.mkdir();source=d/'cohort.vcf';source.write_text(h+row());tables=[];vcfs=[]
 for original in [False,True]:
  label='original' if original else 'rust';selected=d/(label+'.vcf.gz')
  q=call(['SelectVariants','-V',str(source),'-O',str(selected),'-sn','z','-OVI','false','--add-output-vcf-command-line','false'],original);assert q.returncode==0,q.stderr
  assert call(['IndexFeatureFile','-I',str(selected)]).returncode==0
  q=call(['ValidateVariants','-V',str(selected),'-Xtype','REF','-Xtype','IDS'],original);assert q.returncode==0,q.stderr
  out=d/(label+'.tsv');q=call(['VariantsToTable','-V',str(selected),'-O',str(out),*base],original);assert q.returncode==0,q.stderr
  tables.append(out.read_text());vcfs.append(gzip.decompress(selected.read_bytes()).decode())
 assert tables[0]==tables[1]
 data=lambda v:[l for l in v.splitlines() if not l.startswith('##')]
 meta=lambda v:sorted(l for l in v.splitlines() if l.startswith('##'))
 assert data(vcfs[0])==data(vcfs[1]) and meta(vcfs[0])==meta(vcfs[1])
 guards=[]
 for name,rows,opts in [('no-split',row(),['-ASGF','AD']),('false-split',row(),['-ASGF','AD','-SMA','false']),('other-asgf',row(),['-ASGF','PL','-SMA']),('asf',row(),['-ASF','AC','-SMA']),('molten',row(),base+['--moltenize']),('short-ad',row(ad='10,4'),base),('long-ad',row(ad='10,4,6,1'),base),('late-short-ad',row()+row(ad='10,4',pos=11),base),('missing-error',row(ad='.'),base+['--error-if-missing-data']),('late-bad-gt',row()+row(gt='8/9',pos=11),base)]:
  d=O/('guard-'+name);d.mkdir();v=d/'input.vcf';v.write_text(h+rows);out=d/'output.tsv'
  q=call(['VariantsToTable','-V',str(v),'-O',str(out),*opts]);assert q.returncode!=0 and not out.exists()
  out.write_text('previous\n');q=call(['VariantsToTable','-V',str(v),'-O',str(out),*opts]);assert q.returncode!=0 and out.read_text()=='previous\n';guards.append(dict(case=name,exit=q.returncode,absent_and_preserved=True))
 report=json.loads((O/'results.json').read_text());report['guards']=guards;report['pipeline']=dict(full_selected_vcf_equal=vcfs[0]==vcfs[1],data_and_metadata_values_equal=True,header_order_difference='existing SelectVariants preserves input order of non-count metadata',table=tables[0],full_cli_chain=True)
 (O/'results.json').write_text(json.dumps(report,indent=2)+'\n');print('PASS',len(results),'comparisons',len(guards),'guards and full select/validate/export pipeline')
