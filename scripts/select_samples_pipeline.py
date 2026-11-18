#!/usr/bin/env python3
"""Selected multisample VCF feeds table export, using existing pinned local fixtures."""
import hashlib,json,pathlib,subprocess
root=pathlib.Path(__file__).resolve().parents[1];w=root/'tests/work/select-sample-pipeline';w.mkdir(parents=True,exist_ok=True)
jar=root/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar';assert hashlib.file_digest(jar.open('rb'),'sha256').hexdigest()==json.loads((root/'docs/upstream-lock.json').read_text())['local_jar_sha256'];java=['java','-XX:-UsePerfData','-jar',str(jar)]
b=subprocess.run([str(root/'scripts/cargo-local'),'build','--locked','--message-format=json'],capture_output=True,text=True,check=True);binary=next(json.loads(x)['executable'] for x in b.stdout.splitlines() if json.loads(x).get('executable'))
asset=next(a for a in json.loads((root/'docs/select-samples-assets.json').read_text())['files'] if a['path'].endswith('tetraploid-multisample.vcf'));real=root/asset['path'];assert hashlib.sha256(real.read_bytes()).hexdigest()==asset['sha256']
report=[]
for label,source in [('synthetic',root/'tests/work/select-samples/synthetic.vcf'),('real_tetraploid',real)]:
 outputs=[];rows=[]
 for engine,cmd in [('gatk',java),('rust',[binary])]:
  selected=w/(label+'.'+engine+'.vcf');table=w/(label+'.'+engine+'.tsv')
  p=subprocess.run(cmd+['SelectVariants','-V',str(source),'-O',str(selected),'-OVI','false','--add-output-vcf-command-line','false','-select-type','SNP','-select-type','INDEL','--exclude-filtered'],capture_output=True,timeout=90);assert p.returncode==0,p.stderr
  args=['VariantsToTable','-V',str(selected),'-O',str(table)]
  for field in ['CHROM','POS','REF','ALT','FILTER','QUAL']:args+=['-F',field]
  for field in ['GT','DP','GQ','AD','PL']:args+=['-GF',field]
  p=subprocess.run(cmd+args,capture_output=True,timeout=90);(w/(label+'.'+engine+'.stderr')).write_bytes(p.stderr);data=table.read_bytes() if table.exists() else b'';outputs.append(data);rows.append(dict(engine=engine,exit=p.returncode,output_sha256=hashlib.sha256(data).hexdigest(),bytes=len(data)))
 good=all(r['exit']==0 for r in rows) and outputs[0]==outputs[1];print(label,good,flush=True);report.append(dict(case=label,results=rows,**{'pass':good}))
(root/'docs/select-samples-pipeline-results.json').write_text(json.dumps(report,indent=2)+'\n');assert all(r['pass'] for r in report),report
