#!/usr/bin/env python3
"""Real pinned upstream fixtures; only result hashes are tracked, no input redistribution."""
import hashlib,json,pathlib,subprocess
root=pathlib.Path(__file__).resolve().parents[1];work=root/'tests/work/interval-list-upstream';work.mkdir(parents=True,exist_ok=True)
jar=root/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar'
assert hashlib.file_digest(jar.open('rb'),'sha256').hexdigest()==json.loads((root/'docs/upstream-lock.json').read_text())['local_jar_sha256']
for asset in json.loads((root/'docs/upstream-countvariants-assets.json').read_text()):
 assert hashlib.sha256((root/'upstream'/asset['path']).read_bytes()).hexdigest()==asset['sha256']
b=subprocess.run([str(root/'scripts/cargo-local'),'build','--locked','--message-format=json'],cwd=root,capture_output=True,text=True,check=True);binary=next(json.loads(l)['executable'] for l in b.stdout.splitlines() if json.loads(l).get('executable'))
base=root/'upstream/src/test/resources/org/broadinstitute/hellbender/tools';fields=['CHROM','POS','HET','HOM-REF','HOM-VAR','NO-CALL','VAR','NSAMPLES','NCALLED'];args=sum((['-F',f] for f in fields),[])+['--show-filtered','-L','1']
interval_file=work/'selected.interval_list'
headers=[]
for line in (base/'count_variants_withSequenceDict.vcf').read_text().splitlines():
 if line.startswith('##contig=<'):
  attributes=dict(x.split('=',1) for x in line[len('##contig=<'):-1].split(','));headers.append('@SQ\tSN:'+attributes['ID']+'\tLN:'+attributes['length'])
interval_file.write_text('@HD\tVN:1.6\tSO:coordinate\n'+'\n'.join(headers)+'\n1\t1\t249250621\t+\twhole_contig\n')
args[-1]=str(interval_file)
report=[]
for file in ['count_variants_withSequenceDict.vcf']:
 for mode,extra in [('wide',[]),('split_molten',['-SMA','--moltenize'])]:
  name=file+'.'+mode;results=[]
  for engine,cmd in [('gatk',['java','-XX:-UsePerfData','-jar',str(jar)]),('rust',[binary])]:
   out=work/(name+'.'+engine+'.tsv');out.unlink(missing_ok=True)
   p=subprocess.run(cmd+['VariantsToTable','-V',str(base/file),'-O',str(out)]+args+extra,capture_output=True,timeout=60);(work/(name+'.'+engine+'.stderr')).write_bytes(p.stderr)
   data=out.read_bytes() if out.exists() else b'';results.append(dict(engine=engine,exit=p.returncode,stdout=p.stdout.decode(),output_bytes=len(data),output_sha256=hashlib.sha256(data).hexdigest(),lines=data.count(b'\n')))
  good=all(x['exit']==0 and not x['stdout'] and x['output_bytes']>0 for x in results) and all(results[0][k]==results[1][k] for k in ['output_sha256','output_bytes','lines'])
  report.append(dict(case=name,results=results,**{'pass':good}));print(name,good,flush=True)
(root/'docs/interval-list-upstream-results.json').write_text(json.dumps(report,indent=2)+'\n');assert all(r['pass'] for r in report)
