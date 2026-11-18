#!/usr/bin/env python3
"""Variant ID token/list behavior and ordering against the pinned original."""
import concurrent.futures,hashlib,json,pathlib,subprocess
from bam_fixtures import bgzf
root=pathlib.Path(__file__).resolve().parents[1];w=root/'tests/work/select-ids';w.mkdir(parents=True,exist_ok=True)
jar=root/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar';assert hashlib.file_digest(jar.open('rb'),'sha256').hexdigest()==json.loads((root/'docs/upstream-lock.json').read_text())['local_jar_sha256'];java=['java','-XX:-UsePerfData','-jar',str(jar)]
b=subprocess.run([str(root/'scripts/cargo-local'),'build','--locked','--message-format=json'],capture_output=True,text=True,check=True);binary=next(json.loads(x)['executable'] for x in b.stdout.splitlines() if json.loads(x).get('executable'))
h='##fileformat=VCFv4.2\n##contig=<ID=1,length=1000>\n##FORMAT=<ID=GT,Number=1,Type=String,Description="GT">\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ta\tb\n'
ids=['rs1','rs2','rs1;rs2','.','RS1','rs1,rs2','null','rs1','bad']
source=w/'in.vcf';source.write_text(h+''.join(f'1\t{i+1}\t{id}\tA\t'+('AT' if i==1 else 'G')+'\t30\tPASS\t.\tGT\t'+('0/9' if id=='bad' else '0/1')+'\t0/0\n' for i,id in enumerate(ids)))
lists={'normal.list':'# comment\r\n rs1 \r\n\trs2\t\n\nrs1\n','empty.list':'','normal.args':'rs2\n','null.list':'rs1\nnull\nrs2\n','nested.list':str(w/'normal.list')+'\n','whitespace.list':'\u00a0rs1\u00a0\nrs2 # inline\n','bom.list':'\ufeffrs1\n','cr.list':'rs1\rrs2\r'}
for name,text in lists.items():(w/name).write_bytes(text.encode())
compressed=w/'in.vcf.gz';compressed.write_bytes(bgzf(source.read_bytes(),37));p=subprocess.run(java+['IndexFeatureFile','-I',str(compressed)],capture_output=True);assert p.returncode==0,p.stderr
profiles=[('literal',['-ids','rs1']),('case',['--keep-ids','RS1']),('compound',['-ids','rs1;rs2']),('comma',['-ids','rs1,rs2']),('dot',['-ids','.']),('union',['-ids','rs1','-ids','rs2','-ids','rs1']),('exclude',['-xl-ids','rs2']),('both',['-ids','rs1','--exclude-ids','rs2']),('conflict',['-ids','rs1','-xl-ids','rs1']),('null_reset',['-ids','rs1','-ids','null']),('null_then',['-ids','null','-ids','rs2']),('type',['-ids','rs1','-ids','rs2','-select-type','INDEL']),*[(name,['-ids',str(w/name)]) for name in lists]]
flags=['-OVI','false','--add-output-vcf-command-line','false']
jobs=[(mode+'_'+name,path,args,0) for mode,path in [('plain',source),('bgzf',compressed)] for name,args in profiles]
asset=next(a for a in json.loads((root/'docs/upstream-countvariants-assets.json').read_text()) if a['path'].endswith('/count_variants.vcf'));real=root/'upstream'/asset['path'];assert hashlib.sha256(real.read_bytes()).hexdigest()==asset['sha256']
for name,args in [('keep',['-ids','a','-ids','b']),('remove',['-xl-ids','a']),('none',['-ids','absent'])]:jobs.append(('real_'+name,real,args,0))
jobs += [('skip_bad_genotype',source,['-xl-ids','bad','--sites-only-vcf-output','--exclude-non-variants'],0),('decode_bad_genotype',source,['-ids','bad','--sites-only-vcf-output','--exclude-non-variants'],3),('missing_list',source,['-ids',str(w/'missing.list')],1)]
def run(job):
 name,path,args,code=job;rows=[];data=[]
 for engine,cmd in [('gatk',java),('rust',[binary])]:
  out=w/(name+'.'+engine+'.vcf');out.write_text('previous\n');p=subprocess.run(cmd+['SelectVariants','-V',str(path),'-O',str(out)]+flags+args,capture_output=True,timeout=90);(w/(name+'.'+engine+'.stderr')).write_bytes(p.stderr);raw=out.read_bytes();records=b'\n'.join(x for x in raw.splitlines() if not x.startswith(b'##'));data.append(records);rows.append(dict(engine=engine,exit=p.returncode,preserved=raw==b'previous\n',records_sha256=hashlib.sha256(records).hexdigest()))
 good=all(r['exit']==code for r in rows) and (data[0]==data[1] if code==0 else rows[1]['preserved']);print(name,good,flush=True);return dict(case=name,results=rows,classification='exact_records_metadata_difference' if code==0 else 'same_exit_output_protection',**{'pass':good})
with concurrent.futures.ThreadPoolExecutor(max_workers=3) as pool:report=list(pool.map(run,jobs))
# Rust-only explicit bounds and invalid encoding protections.
for name,content in [('bytes.list',b'x'*(8*1024*1024+1)),('count.list',''.join(str(i)+'\n' for i in range(100001)).encode()),('invalid.list',b'\xff\xfe')]:
 p=w/name;p.write_bytes(content);out=w/(name+'.output.vcf');out.write_text('previous\n');result=subprocess.run([binary,'SelectVariants','-V',str(source),'-O',str(out)]+flags+['-ids',str(p)],capture_output=True,timeout=30);good=result.returncode==2 and out.read_bytes()==b'previous\n';report.append(dict(case=name,exit=result.returncode,classification='explicit_resource_or_encoding_limit',**{'pass':good}));print(name,good,flush=True)
(root/'docs/select-ids-results.json').write_text(json.dumps(report,indent=2)+'\n');assert all(r['pass'] for r in report),[r for r in report if not r['pass']]
