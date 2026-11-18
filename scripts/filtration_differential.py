#!/usr/bin/env python3
"""Pinned scalar hard-filter semantics, boundary failures and workflow comparison."""
import concurrent.futures,hashlib,json,pathlib,subprocess
from bam_fixtures import bgzf
root=pathlib.Path(__file__).resolve().parents[1];w=root/'tests/work/filtration';w.mkdir(parents=True,exist_ok=True)
jar=root/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar';assert hashlib.file_digest(jar.open('rb'),'sha256').hexdigest()==json.loads((root/'docs/upstream-lock.json').read_text())['local_jar_sha256'];java=['java','-XX:-UsePerfData','-jar',str(jar)]
b=subprocess.run([str(root/'scripts/cargo-local'),'build','--locked','--message-format=json'],capture_output=True,text=True,check=True);binary=next(json.loads(x)['executable'] for x in b.stdout.splitlines() if json.loads(x).get('executable'))
fields=['QD','FS','SOR','MQ','MQRankSum','ReadPosRankSum','DP']
h='##fileformat=VCFv4.2\n##contig=<ID=1,length=10000>\n##FILTER=<ID=old,Description="old">\n'+''.join(f'##INFO=<ID={f},Number=1,Type={"Integer" if f=="DP" else "Float"},Description="annotation, quoted \\\"text\\\"">\n' for f in fields)+'##FORMAT=<ID=GT,Number=1,Type=String,Description="GT">\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ta\tb\n'
values=['-12.5','-8.0','-0.0','0','1.9999','2.0','3.0','30.0','40.0','60.0','100.0',None]
source=w/'in.vcf';source.write_text(h+''.join(f'1\t{i+1}\trs{i}\tA\t'+('AT' if i%2 else 'G')+f'\t{int(float(v)) if v is not None and float(v)>=0 else "."}\t'+['.','PASS','old'][i%3]+'\t'+(';'.join(f'{f}={int(float(v)) if f=="DP" else v}' for f in fields) if v is not None else '.')+'\tGT\t0/1\t1/1\n' for i,v in enumerate(values)))
compressed=w/'in.vcf.gz';compressed.write_bytes(bgzf(source.read_bytes(),43));p=subprocess.run(java+['IndexFeatureFile','-I',str(compressed)],capture_output=True);assert p.returncode==0,p.stderr
flags=['-OVI','false','--add-output-vcf-command-line','false']
def filters(pairs):return [x for expr,name in pairs for x in ['--filter-expression',expr,'--filter-name',name]]
workflow=[('QD < 2.0','QD2'),('QUAL < 30.0','QUAL30'),('SOR > 3.0','SOR3'),('FS > 60.0','FS60'),('MQ < 40.0','MQ40'),('MQRankSum < -12.5','MQRankSum-12.5'),('ReadPosRankSum < -8.0','ReadPosRankSum-8')]
profiles=[('workflow',filters(workflow)),('zero',filters([('QD < 0.0','negative'),('QD >= 0.0','positive')])),('inclusive',filters([('QD <= 2.0','low'),('QD >= 2.0','high')])),('depth',filters([('DP < 2.0','lowDP')])),('exponent',filters([('QD > 6.0e1','highQD')])),('spaces',filters([('  QD   <   2.0  ','space')]))]
jobs=[(mode+'_'+name,path,args,0,None) for mode,path in [('plain',source),('bgzf',compressed)] for name,args in profiles]
assets=json.loads((root/'docs/select-samples-assets.json').read_text())['files']
real=root/next(a['path'] for a in assets if 'tetraploid' in a['path']);assert hashlib.sha256(real.read_bytes()).hexdigest()==next(a['sha256'] for a in assets if 'tetraploid' in a['path'])
jobs.append(('real',real,filters(workflow),0,None))
def fixture(name,text):
 path=w/(name+'.vcf');path.write_text(text);return path
for name,qual,info,code,rust in [('dot','30','QD=.',3,None),('text','30','QD=oops',3,None),('flag','30','QD',3,None),('missing','.','.',0,None),('sentinel','-1','.',0,None),('signedzero','-0.0','QD=-0.0',0,None),('rounding','1.9999','QD=1.0',0,None),('infinity','30','QD=Infinity',0,2),('nan','30','QD=NaN',0,2),('array','30','QD=1.0,2.0',0,2),('duplicate','30','QD=1.0;QD=3.0',0,2)]:
 path=fixture(name,h+f'1\t1\t.\tA\tG\t{qual}\t.\t{info}\tGT\t0/1\t0/0\n');jobs.append((name,path,filters([('QD < 2.0','low'),('QUAL < 30.0','qual')]),code,rust))
for name,header,code,rust in [('missingdecl',h.replace(next(x+'\n' for x in h.splitlines() if x.startswith('##INFO=<ID=QD,')),''),3,2),('numberA',h.replace('ID=QD,Number=1','ID=QD,Number=A'),0,2),('string',h.replace('ID=QD,Number=1,Type=Float','ID=QD,Number=1,Type=String'),0,2),('unsorted',h.replace('\ta\tb\n','\tb\ta\n'),0,2)]:
 path=fixture(name,header+'1\t1\t.\tA\tG\t30\t.\tQD=1.0\tGT\t0/1\t0/0\n');jobs.append((name,path,filters([('QD < 2.0','low')]),code,rust))
# The JEXL integer-literal trap is deliberately rejected rather than approximated.
jobs.append(('integer_literal',source,filters([('QD < 2','low')]),3,2))
def canonical(raw):
 out=[]
 for line in raw.decode().splitlines():
  if line.startswith('##'):continue
  c=line.split('\t')
  if not line.startswith('#'):
   c[5]=float(c[5]) if c[5]!='.' else None;c[7]=sorted(c[7].split(';'))
  out.append(c)
 return out
def run(job):
 name,path,args,code,rust=job;rows=[];data=[];raws=[]
 for engine,cmd in [('gatk',java),('rust',[binary])]:
  out=w/(name+'.'+engine+'.vcf');out.write_text('previous\n');p=subprocess.run(cmd+['VariantFiltration','-V',str(path),'-O',str(out)]+flags+args,capture_output=True,timeout=90);(w/(name+'.'+engine+'.stderr')).write_bytes(p.stderr);raw=out.read_bytes();raws.append(raw);data.append(canonical(raw) if p.returncode==0 else None);rows.append(dict(engine=engine,exit=p.returncode,preserved=raw==b'previous\n',output_sha256=hashlib.sha256(raw).hexdigest()))
 good=rows[0]['exit']==code and rows[1]['exit']==(code if rust is None else rust)
 if code==0 and rust is None:
  if name in ('sentinel','rounding'):
   q=[d[1][5] for d in data];good &= q==([None,-1.0] if name=='sentinel' else [2.0,1.9999])
   for d in data:d[1][5]=None
  good &= data[0]==data[1]
  # New FILTER declarations must agree exactly, including expression descriptions.
  expected=[x for x in raws[0].splitlines() if x.startswith(b'##FILTER=')];actual=[x for x in raws[1].splitlines() if x.startswith(b'##FILTER=')];good &= sorted(expected)==sorted(actual)
 else:good &= rows[1]['preserved']
 print(name,good,rows if not good else '',flush=True);return dict(case=name,results=rows,classification='explicit_preserved_QUAL_difference' if name in ('sentinel','rounding') else 'semantic_records_and_filter_headers' if code==0 and rust is None else 'explicit_unsupported_difference' if rust is not None else 'same_exit_output_protection',**{'pass':bool(good)})
with concurrent.futures.ThreadPoolExecutor(max_workers=3) as pool:report=list(pool.map(run,jobs))
# End-to-end SNP selection -> hard filtering -> table, including sample payloads.
outputs=[]
for engine,cmd in [('gatk',java),('rust',[binary])]:
 selected=w/(engine+'.selected.vcf');filtered=w/(engine+'.filtered.vcf');table=w/(engine+'.table.tsv')
 for args in [['SelectVariants','-V',str(source),'-O',str(selected),'-select-type','SNP']+flags,['VariantFiltration','-V',str(selected),'-O',str(filtered)]+flags+filters(workflow),['VariantsToTable','-V',str(filtered),'-O',str(table),'-F','CHROM','-F','POS','-F','FILTER','-F','QD','-GF','GT','--show-filtered']]:
  p=subprocess.run(cmd+args,capture_output=True);assert p.returncode==0,p.stderr
 outputs.append(table.read_bytes())
def table_canonical(data):
 rows=[l.split('\t') for l in data.decode().splitlines()]
 for row in rows[1:]:row[2]=sorted(row[2].split(','))
 return rows
report.append(dict(case='select_filter_table_workflow',classification='semantic_table_FILTER_order_difference',**{'pass':table_canonical(outputs[0])==table_canonical(outputs[1])}))
(root/'docs/filtration-results.json').write_text(json.dumps(report,indent=2)+'\n');assert all(r['pass'] for r in report),[r for r in report if not r['pass']]
