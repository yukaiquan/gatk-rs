#!/usr/bin/env python3
"""CLI/late corruption oracle checks plus explicit unsupported-scope/output safeguards."""
import hashlib,json,pathlib,subprocess
root=pathlib.Path(__file__).resolve().parents[1];work=root/'tests/work/select-safety';work.mkdir(parents=True,exist_ok=True)
jar=root/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar';assert hashlib.file_digest(jar.open('rb'),'sha256').hexdigest()==json.loads((root/'docs/upstream-lock.json').read_text())['local_jar_sha256'];java=['java','-XX:-UsePerfData','-jar',str(jar)]
b=subprocess.run([str(root/'scripts/cargo-local'),'build','--locked','--message-format=json'],capture_output=True,text=True,check=True);binary=next(json.loads(x)['executable'] for x in b.stdout.splitlines() if json.loads(x).get('executable'))
header='##fileformat=VCFv4.2\n##contig=<ID=chr1,length=100>\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n';row='chr1\t1\t.\tA\tG\t30\tPASS\t.\n';flags=['-OVI','false','--add-output-vcf-command-line','false']
cases=[('unknown_type',header+row,['-select-type','banana'],1,True),('unknown_restriction',header+row,['--restrict-alleles-to','banana'],1,True),('bad_position',header+row+row.replace('\t1\t','\t-1\t'),[],3,True),('bad_ref',header+row+row.replace('\tA\t','\tX\t'),[],3,True),('unsorted_samples',header.rstrip('\n')+'\tFORMAT\tz\ta\n'+row.rstrip('\n')+'\tGT\t0/1\t0/0\n',[],2,False),('breakend',header+row.replace('\tG\t','\tG[chr1:9[\t'),[],2,False),('interval_padding',header+row,['-L','chr1','-ip','1'],1,False),('sample_selection',header+row,['-sn','sample'],1,False),('index_enabled',header+row,['-OVI','true'],1,False)]
report=[]
for name,text,args,code,oracle in cases:
 source=work/(name+'.vcf');source.write_text(text);results=[]
 for engine,cmd in ([('gatk',java),('rust',[binary])] if oracle else [('rust',[binary])]):
  output=work/(name+'.'+engine+'.vcf');output.write_text('previous\n')
  p=subprocess.run(cmd+['SelectVariants','-V',str(source),'-O',str(output)]+flags+args,capture_output=True,timeout=90)
  (work/(name+'.'+engine+'.stderr')).write_bytes(p.stderr)
  results.append(dict(engine=engine,exit=p.returncode,preserved=output.read_text()=='previous\n',error=bool(p.stderr)))
 good=all(r['exit']==code and r['error'] for r in results) and results[-1]['preserved']
 report.append(dict(case=name,results=results,classification='same_exit_rust_preserves_output' if oracle else 'explicit_unsupported_scope',**{'pass':good}));print(name,good,flush=True)
source=work/'good.vcf';source.write_text(header+row)
for name in ['same_path','symlink','sidecar_idx','sidecar_csi','sidecar_tbi','unsupported_output','publish_directory','missing_explicit_flags']:
 output=work/(name+('.bcf' if name=='unsupported_output' else '.vcf'));output.unlink(missing_ok=True) if output.is_symlink() or output.is_file() else None
 if name=='same_path':output=source
 elif name=='symlink':output.symlink_to(source)
 elif name=='publish_directory':output.mkdir(exist_ok=True)
 else:output.write_text('previous\n')
 if name.startswith('sidecar_'):pathlib.Path(str(output)+'.'+name.split('_')[1]).write_text('old-index')
 before=source.read_bytes();p=subprocess.run([binary,'SelectVariants','-V',str(source),'-O',str(output)]+([] if name=='missing_explicit_flags' else flags),capture_output=True)
 expected=2 if name=='publish_directory' else 1
 good=p.returncode==expected and source.read_bytes()==before and (output.is_dir() or output.read_bytes()==(before if name in ['same_path','symlink'] else b'previous\n')) and not list(work.glob('.gatk-rust-vcf-*.tmp'))
 report.append(dict(case=name,exit=p.returncode,classification='output_protection',**{'pass':good}));print(name,good,flush=True)
# Size and compressed-input failure paths must preserve a previous destination.
from bam_fixtures import bgzf
for name,code in [('output_limit',2),('missing_index',2),('bad_crc',3)]:
 source=work/(name+('.vcf' if name=='output_limit' else '.vcf.gz'))
 if name=='output_limit':
  with source.open('w') as f:
   f.write('##fileformat=VCFv4.2\n')
   line='##source='+('x'*1024)+'\n'
   for _ in range(65536):f.write(line)
   f.write(header.split('\n',1)[1]+row)
 else:
  source.write_bytes(bgzf((header+row).encode(),37))
  if name=='bad_crc':
   p=subprocess.run(java+['IndexFeatureFile','-I',str(source)],capture_output=True);assert p.returncode==0,p.stderr
   data=bytearray(source.read_bytes());size=int.from_bytes(data[16:18],'little')+1;data[size-8]^=1;source.write_bytes(data)
 output=work/(name+'.output.vcf');output.write_text('previous\n')
 p=subprocess.run([binary,'SelectVariants','-V',str(source),'-O',str(output)]+flags,capture_output=True,timeout=90)
 good=p.returncode==code and output.read_text()=='previous\n' and not list(work.glob('.gatk-rust-vcf-*.tmp'))
 report.append(dict(case=name,exit=p.returncode,classification='bounded_resource_or_corrupt_input_protection',**{'pass':good}));print(name,good,flush=True)
(root/'docs/select-variants-safety-results.json').write_text(json.dumps(report,indent=2)+'\n');assert all(r['pass'] for r in report),[r for r in report if not r['pass']]
