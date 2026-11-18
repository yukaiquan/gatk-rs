#!/usr/bin/env python3
"""Index failure boundaries, explicit resource limits and atomic source/index protection."""
import concurrent.futures,gzip,hashlib,json,pathlib,subprocess
from bam_fixtures import bgzf,block
root=pathlib.Path(__file__).resolve().parents[1];w=root/'tests/work/vcf-index-safety';w.mkdir(parents=True,exist_ok=True)
jar=root/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar';assert hashlib.file_digest(jar.open('rb'),'sha256').hexdigest()==json.loads((root/'docs/upstream-lock.json').read_text())['local_jar_sha256'];java=['java','-XX:-UsePerfData','-jar',str(jar)]
b=subprocess.run([str(root/'scripts/cargo-local'),'build','--locked','--message-format=json'],capture_output=True,text=True,check=True);binary=next(json.loads(x)['executable'] for x in b.stdout.splitlines() if json.loads(x).get('executable'))
h='##fileformat=VCFv4.2\n##contig=<ID=1,length=600000000>\n##INFO=<ID=END,Number=1,Type=Integer,Description="end">\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n'
def row(c=1,p=1,info='.'):return f'{c}\t{p}\t.\tA\tG\t30\tPASS\t{info}\n'
valid=bgzf((h+row()).encode());source=w/'source.vcf.gz';source.write_bytes(valid)
cases=[('decreasing',bgzf((h+row(p=2)+row()).encode()),2,2),('regrouped',bgzf((h+row()+row(c=2)+row()).encode()),2,2),('too_large_pos',bgzf((h+row(p=536870913)).encode()),0,2),('too_large_end',bgzf((h+row(info='END=536870913')).encode()),0,2),('duplicate_end',bgzf((h+row(info='END=2;END=3')).encode()),0,2),('invalid_position',bgzf((h+row(p='bad')).encode()),2,3),('invalid_end',bgzf((h+row(p=2,info='END=1')).encode()),0,3),('empty_member',block(b'')+valid,2,2),('mid_empty',block(h.encode())+block(b'')+block(row().encode()),0,2),('truncated',valid[:-9],3,3),('bad_crc',valid[:-36]+bytes([valid[-36]^1])+valid[-35:],0,3),('gzip',gzip.compress((h+row()).encode()),2,3),('unicode_contig',bgzf((h+row(c='染色体')).encode()),0,2)]
def run(item):
 name,data,oracle,expected=item;rows=[]
 for engine,cmd in [('gatk',java),('rust',[binary])]:
  path=w/(name+'.'+engine+'.vcf.gz');path.write_bytes(data);out=w/(name+'.'+engine+'.tbi');out.write_bytes(b'previous index');p=subprocess.run(cmd+['IndexFeatureFile','-I',str(path),'-O',str(out)],capture_output=True,timeout=90);(w/(name+'.'+engine+'.stderr')).write_bytes(p.stderr);rows.append(dict(engine=engine,exit=p.returncode,preserved=out.read_bytes()==b'previous index',source_unchanged=path.read_bytes()==data))
 good=rows[1]['exit']==expected and rows[1]['preserved'] and all(r['source_unchanged'] for r in rows) and rows[0]['exit']==oracle
 print(name,rows[0]['exit'],rows[1]['exit'],good,flush=True);return dict(case=name,results=rows,classification='matching_failure_output_protection' if rows[0]['exit']==expected else 'explicit_stricter_or_error_code_difference',**{'pass':good})
with concurrent.futures.ThreadPoolExecutor(max_workers=3) as pool:report=list(pool.map(run,cases))
# Guard the output and the source independently.
for name in ['symlink','hardlink','directory','missing_parent','wrong_suffix','plain_input','custom_output','long_aliases']:
 out=w/(name+'.tbi');path=source
 if out.is_file() or out.is_symlink():out.unlink()
 if name=='symlink':out.symlink_to(source)
 elif name=='hardlink':out.hardlink_to(source)
 elif name=='directory':out.mkdir(exist_ok=True)
 elif name=='missing_parent':out=w/'absent'/out.name
 elif name=='wrong_suffix':out=w/'wrong.idx';out.write_bytes(b'previous index')
 else:out.write_bytes(b'previous index')
 if name=='plain_input':path=w/'source.vcf';path.write_text(h+row())
 before=path.read_bytes();args=['IndexFeatureFile','--input' if name=='long_aliases' else '-I',str(path),'--output' if name=='long_aliases' else '-O',str(out)];p=subprocess.run([binary]+args,capture_output=True)
 good=p.returncode==(0 if name in ['custom_output','long_aliases'] else 2) and path.read_bytes()==before and not list(w.glob('.gatk-rust-index-*.tmp'))
 if name in ['custom_output','long_aliases']:good &= gzip.decompress(out.read_bytes()).startswith(b'TBI\x01') and p.stdout.decode()==f'Tool returned:\n{out}\n'
 elif name=='directory':good &= out.is_dir()
 elif name=='missing_parent':good &= not out.exists()
 elif name not in ['symlink','hardlink']:good &= out.read_bytes()==b'previous index'
 report.append(dict(case=name,exit=p.returncode,**{'pass':good}));print(name,good,flush=True)
# Resource cases are intentionally Rust-only and must preserve any prior index.
large_cases={'compressed_limit':b'x'*(64*1024*1024+1),'decoded_limit':bgzf((h+'x'*(64*1024*1024)).encode()),'record_limit':bgzf((h+row()*1_000_001).encode()),'linear_limit':bgzf((h+''.join(row(c='c'+str(i),p=536870912) for i in range(62))).encode()),'name_limit':bgzf((h+''.join(row(c=str(i)+'x'*(1024-len(str(i)))) for i in range(8193))).encode()),'reference_limit':bgzf((h+''.join(row(c='c'+str(i)) for i in range(100001))).encode())}
for name,data in large_cases.items():
 path=w/(name+'.vcf.gz');path.write_bytes(data);out=pathlib.Path(str(path)+'.tbi');out.write_bytes(b'previous index');p=subprocess.run([binary,'IndexFeatureFile','-I',str(path)],capture_output=True,timeout=90);good=p.returncode==2 and out.read_bytes()==b'previous index' and hashlib.file_digest(path.open('rb'),'sha256').hexdigest()==hashlib.sha256(data).hexdigest() and not list(w.glob('.gatk-rust-index-*.tmp'));report.append(dict(case=name,exit=p.returncode,**{'pass':good}));print(name,good,flush=True)
(root/'docs/vcf-index-safety-results.json').write_text(json.dumps(report,indent=2)+'\n');assert all(r['pass'] for r in report),[r for r in report if not r['pass']]
