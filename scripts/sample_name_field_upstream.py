#!/usr/bin/env python3
"""Real pinned upstream fixtures; only result hashes are tracked, no input redistribution."""
import hashlib,json,pathlib,subprocess
root=pathlib.Path(__file__).resolve().parents[1];work=root/'tests/work/sample-name-field-upstream';work.mkdir(parents=True,exist_ok=True)
jar=root/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar'
assert hashlib.file_digest(jar.open('rb'),'sha256').hexdigest()==json.loads((root/'docs/upstream-lock.json').read_text())['local_jar_sha256']
for asset in json.loads((root/'docs/upstream-countvariants-assets.json').read_text()):
 assert hashlib.sha256((root/'upstream'/asset['path']).read_bytes()).hexdigest()==asset['sha256']
b=subprocess.run([str(root/'scripts/cargo-local'),'build','--locked','--message-format=json'],cwd=root,capture_output=True,text=True,check=True);binary=next(json.loads(l)['executable'] for l in b.stdout.splitlines() if json.loads(l).get('executable'))
base=root/'upstream/src/test/resources/org/broadinstitute/hellbender/tools';fields=['CHROM','POS','SAMPLE_NAME','NSAMPLES'];args=sum((['-F',f] for f in fields),[])+['--show-filtered']
report=[]
for file in ['count_variants.vcf','count_variants.blockgz.gz','count_variants_withSequenceDict.vcf']:
 for mode,extra in [('wide',[]),('split_molten',['-SMA','--moltenize'])]:
  name=file+'.'+mode;results=[]
  for engine,cmd in [('gatk',['java','-XX:-UsePerfData','-jar',str(jar)]),('rust',[binary])]:
   out=work/(name+'.'+engine+'.tsv');out.unlink(missing_ok=True)
   p=subprocess.run(cmd+['VariantsToTable','-V',str(base/file),'-O',str(out)]+args+extra,capture_output=True,timeout=60);(work/(name+'.'+engine+'.stderr')).write_bytes(p.stderr)
   data=out.read_bytes() if out.exists() else b'';results.append(dict(engine=engine,exit=p.returncode,stdout=p.stdout.decode(),output_bytes=len(data),output_sha256=hashlib.sha256(data).hexdigest(),lines=data.count(b'\n')))
  # These original fixtures have no samples: both engines fail with exit 3.
  # Original publishes a header; Rust deliberately preserves the destination.
  good=all(x['exit']==3 and not x['stdout'] for x in results) and results[0]['lines']==1 and results[1]['output_bytes']==0
  out=work/(name+'.protected');out.write_bytes(b'previous\n')
  p=subprocess.run([binary,'VariantsToTable','-V',str(base/file),'-O',str(out)]+args+extra,capture_output=True,timeout=30)
  protected=p.returncode==3 and out.read_bytes()==b'previous\n';good=good and protected
  report.append(dict(case=name,results=results,output_preserved=protected,classification='same_exit_preserved_output_difference',**{'pass':good}));print(name,good,flush=True)
(root/'docs/sample-name-field-upstream-results.json').write_text(json.dumps(report,indent=2)+'\n');assert all(r['pass'] for r in report)
