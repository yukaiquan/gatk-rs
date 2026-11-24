#!/usr/bin/env python3
"""Lazy sorted genotypes and explicit unsafe sample-order/scope rejection."""
import argparse,concurrent.futures,hashlib,json,pathlib,subprocess
p=argparse.ArgumentParser();p.add_argument('--synthetic-only',action='store_true');args=p.parse_args()
root=pathlib.Path(__file__).resolve().parents[1];work=root/'tests/work/select-sample-edges';work.mkdir(parents=True,exist_ok=True)
jar=root/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar';assert hashlib.file_digest(jar.open('rb'),'sha256').hexdigest()==json.loads((root/'docs/upstream-lock.json').read_text())['local_jar_sha256'];java=['java','-XX:-UsePerfData','-jar',str(jar)]
b=subprocess.run([str(root/'scripts/cargo-local'),'build','--locked','--message-format=json'],capture_output=True,text=True,check=True);binary=next(json.loads(x)['executable'] for x in b.stdout.splitlines() if json.loads(x).get('executable'))
h='##fileformat=VCFv4.2\n##contig=<ID=1,length=100>\n##FORMAT=<ID=GT,Number=1,Type=String,Description="GT">\n##FORMAT=<ID=DP,Number=1,Type=Integer,Description="DP">\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t'
def vcf(names,calls='0/1:8\t1|1:9',fmt='GT:DP'):return h+names+'\n1\t1\t.\tA\tG\t30\tPASS\t.\t'+fmt+'\t'+calls+'\n'
flags=['-OVI','false','--add-output-vcf-command-line','false']
cases=[('sorted',vcf('a\tz'),[],0,0),('single',vcf('a','0/1:8'),[],0,0),('unicode_utf16_sorted',vcf('\U00010000\t\ue000'),[],0,2),('lazy_invalid_gt',vcf('a\tz','0/9:8\t1|1:9'),[],0,0),('lazy_invalid_dp',vcf('a\tz','0/1:bad\t1|1:9'),[],0,0),('lazy_extra_format_values',vcf('a\tz','0/1:8:9\t1|1:9'),[],0,0),('missing_trailing_values',vcf('a\tz','0/1\t./.'),[],0,0),('empty_records',h+'a\tz\n',[],0,0),('unsorted',vcf('z\ta'),[],0,2),('unicode_utf8_sorted_only',vcf('\ue000\t\U00010000'),[],0,2),('duplicate_samples',vcf('a\ta'),[],0,3),('truncated_columns',vcf('a\tz','0/1:8'),[],0,3),('sample_subset',vcf('a\tz'),['-sn','a'],0,0)]
if not args.synthetic_only:
 asset=next(a for a in json.loads((root/'docs/select-samples-assets.json').read_text())['files'] if a['path'].endswith('vcfexample2.vcf'))
 real=root/asset['path'];assert hashlib.sha256(real.read_bytes()).hexdigest()==asset['sha256']
 cases.append(('real_unsorted_trailing_column',real.read_text(),[],0,3))
def run(c):
 name,text,args,gcode,rcode=c;source=work/(name+'.vcf');source.write_text(text);results=[];outputs=[]
 for engine,cmd in [('gatk',java),('rust',[binary])]:
  out=work/(name+'.'+engine+'.vcf');out.write_text('previous\n');p=subprocess.run(cmd+['SelectVariants','-V',str(source),'-O',str(out)]+flags+args,capture_output=True,timeout=90);(work/(name+'.'+engine+'.stderr')).write_bytes(p.stderr);data=out.read_bytes();records=b'\n'.join(l for l in data.splitlines() if not l.startswith(b'##'));outputs.append(records);results.append(dict(engine=engine,exit=p.returncode,preserved=data==b'previous\n',sha256=hashlib.sha256(records).hexdigest()))
 good=results[0]['exit']==gcode and results[1]['exit']==rcode and (outputs[0]==outputs[1] if rcode==0 else results[1]['preserved'])
 classification='lazy_payload_preserved_not_validation' if name.startswith('lazy') else ('exact_records_metadata_difference' if rcode==0 else ('same_exit_output_protection' if rcode==gcode else 'explicit_unsupported_scope'))
 print(name,good,flush=True);return dict(case=name,results=results,classification=classification,**{'pass':good})
with concurrent.futures.ThreadPoolExecutor(max_workers=3) as pool:report=list(pool.map(run,cases))
(root/('docs/select-subset-samples-edge-regression.json' if args.synthetic_only else 'docs/select-samples-edge-results.json')).write_text(json.dumps(report,indent=2)+'\n');assert all(r['pass'] for r in report),[r for r in report if not r['pass']]
