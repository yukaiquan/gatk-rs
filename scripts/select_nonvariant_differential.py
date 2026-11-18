#!/usr/bin/env python3
"""Genotype-based polymorphism selection, sites-only writing, annotation preservation and errors."""
import concurrent.futures,hashlib,json,pathlib,subprocess
from bam_fixtures import bgzf
root=pathlib.Path(__file__).resolve().parents[1];w=root/'tests/work/select-nonvariant';w.mkdir(parents=True,exist_ok=True)
jar=root/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar';assert hashlib.file_digest(jar.open('rb'),'sha256').hexdigest()==json.loads((root/'docs/upstream-lock.json').read_text())['local_jar_sha256'];java=['java','-XX:-UsePerfData','-jar',str(jar)]
b=subprocess.run([str(root/'scripts/cargo-local'),'build','--locked','--message-format=json'],capture_output=True,text=True,check=True);binary=next(json.loads(x)['executable'] for x in b.stdout.splitlines() if json.loads(x).get('executable'))
h='##fileformat=VCFv4.2\n##contig=<ID=1,length=1000>\n##FILTER=<ID=q,Description="bad">\n'
for key,num,kind in [('GT','1','String'),('DP','1','Integer'),('FT','1','String')]:h+=f'##FORMAT=<ID={key},Number={num},Type={kind},Description="Synthetic">\n'
for key,num,kind in [('AC','A','Integer'),('AF','A','Float'),('AN','1','Integer')]:h+=f'##INFO=<ID={key},Number={num},Type={kind},Description="Intentionally unchanged">\n'
h+='#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO'
r=[('G','0/0:PASS:8','0:PASS:7'),('G','./.:.:.','.:.:.'),('G','0/1:PASS:8','0/0:.:8'),('G','./1:PASS:8','0/.:.:8'),('G','0/1:q:8','0/0:.:8'),('G','0/1:.:8','1/1:.:8'),('*','0/1:PASS:8','0/0:.:8'),('<*:DEL>','0/1:PASS:8','0/0:.:8'),('*,G','0/1:PASS:8','0/0:.:8'),('<NON_REF>','0/1:PASS:8','0/0:.:8'),('.','0/0:PASS:8','0:.:8'),('AT','0/0/0/1:PASS:8','1|1|1|1:.:8')]
rows=[]
for i,(alt,a,bcall) in enumerate(r):
 info='AC='+','.join(['7']*len(alt.split(',')))+';AF='+','.join(['0.7']*len(alt.split(',')))+';AN=99'
 rows.append(f'1\t{i+1}\tv{i}\tA\t{alt}\t30\t'+('q' if i==5 else 'PASS')+f'\t{info}\tGT:FT:DP\t{a}\t{bcall}\n')
plain=w/'samples.vcf';plain.write_text(h+'\tFORMAT\ta\tb\n'+''.join(rows))
site=w/'sites.vcf';site.write_text(h+'\n'+''.join('\t'.join(line.rstrip('\n').split('\t')[:8])+'\n' for line in rows))
empty=w/'empty.vcf';empty.write_text(h+'\tFORMAT\ta\tb\n')
asset=next(a for a in json.loads((root/'docs/select-samples-assets.json').read_text())['files'] if a['path'].endswith('tetraploid-multisample.vcf'));real=root/asset['path'];assert hashlib.sha256(real.read_bytes()).hexdigest()==asset['sha256']
sources=[('samples',plain),('sites',site),('empty',empty),('real',real)]
for name,path in [('samples_bgzf',plain),('real_bgzf',real)]:
 compressed=w/(name+'.vcf.gz');compressed.write_bytes(bgzf(path.read_bytes(),37));p=subprocess.run(java+['IndexFeatureFile','-I',str(compressed)],capture_output=True);assert p.returncode==0,p.stderr;sources.append((name,compressed))
flags=['-OVI','false','--add-output-vcf-command-line','false']
only=['--sites-only-vcf-output'];nonvar=only+['--exclude-non-variants']
profiles=[('sites_only',only),('nonvariant',nonvar),('filtered',nonvar+['--exclude-filtered']),('false',only+['--exclude-non-variants','false']),('snp',nonvar+['-select-type','SNP']),('multiallelic',nonvar+['--restrict-alleles-to','MULTIALLELIC'])]
jobs=[(label+'_'+name,source,args,0,0) for label,source in sources for name,args in profiles]
for name,calls,args,gcode,rcode in [('bad_gt','0/9:PASS:8',nonvar,3,3),('bad_dp','0/1:PASS:bad',nonvar,3,3),('filtered_bad_dp','0/1:q:bad',nonvar,3,3),('type_excluded_bad_gt','0/9:PASS:8',nonvar+['-select-type','INDEL'],0,0),('disabled_lazy_bad_gt','0/9:PASS:8',only,0,0),('requires_sites','0/1:PASS:8',['--exclude-non-variants'],0,1),('duplicate_format','0/1:PASS:8',nonvar,0,2)]:
 source=w/(name+'.vcf');text=h+'\tFORMAT\ta\tb\n'+rows[2].replace(r[2][1],calls)
 if name=='duplicate_format':text=text.replace('GT:FT:DP','GT:FT:FT')
 source.write_text(text);jobs.append((name,source,args,gcode,rcode))
def run(job):
 name,source,args,gcode,rcode=job;results=[];outdata=[]
 for engine,cmd in [('gatk',java),('rust',[binary])]:
  out=w/(name+'.'+engine+'.vcf');out.write_text('previous\n');p=subprocess.run(cmd+['SelectVariants','-V',str(source),'-O',str(out)]+flags+args,capture_output=True,timeout=90);(w/(name+'.'+engine+'.stderr')).write_bytes(p.stderr);data=out.read_bytes();record=b'\n'.join(l for l in data.splitlines() if not l.startswith(b'##'));outdata.append(record);results.append(dict(engine=engine,exit=p.returncode,preserved=data==b'previous\n',record_sha256=hashlib.sha256(record).hexdigest()))
 good=results[0]['exit']==gcode and results[1]['exit']==rcode and (outdata[0]==outdata[1] if rcode==0 else results[1]['preserved'])
 print(name,good,flush=True);return dict(case=name,results=results,classification='exact_records_metadata_difference' if rcode==0 else ('same_exit_output_protection' if gcode==rcode else 'explicit_unsupported_scope'),**{'pass':good})
with concurrent.futures.ThreadPoolExecutor(max_workers=3) as pool:report=list(pool.map(run,jobs))
(root/'docs/select-nonvariant-results.json').write_text(json.dumps(report,indent=2)+'\n');assert all(x['pass'] for x in report),[x for x in report if not x['pass']]
