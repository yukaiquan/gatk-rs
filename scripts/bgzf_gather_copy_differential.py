#!/usr/bin/env python3
"""Compare compressed gVCF gathering with original block-copy behavior and explicit stricter boundaries."""
import gzip,hashlib,json,pathlib,subprocess
from bam_fixtures import bgzf
root=pathlib.Path(__file__).resolve().parents[1];w=root/'tests/work/bgzf-gather-copy';w.mkdir(parents=True,exist_ok=True)
jar=root/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar';assert hashlib.file_digest(jar.open('rb'),'sha256').hexdigest()==json.loads((root/'docs/upstream-lock.json').read_text())['local_jar_sha256'];java=['java','-XX:-UsePerfData','-jar',str(jar)]
b=subprocess.run([str(root/'scripts/cargo-local'),'build','--locked','--message-format=json'],capture_output=True,text=True,check=True);binary=next(json.loads(x)['executable'] for x in b.stdout.splitlines() if json.loads(x).get('executable'))
h='##fileformat=VCFv4.2\n##contig=<ID=1,length=1000>\n##ALT=<ID=NON_REF,Description="Any alternate">\n##INFO=<ID=END,Number=1,Type=Integer,Description="end">\n##FORMAT=<ID=GT,Number=1,Type=String,Description="GT">\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tsample\n'
def row(pos,end):return f'1\t{pos}\t.\tA\t<NON_REF>\t.\t.\tEND={end}\tGT\t0/0\n'
for name,body in [('a',row(1,99)+row(100,109)),('b',row(110,200)),('overlap',row(50,150)),('empty','')]: (w/(name+'.g.vcf.gz')).write_bytes(bgzf((h+body).encode(),31))
report=[]
for name,parts,rustcode in [('valid',['a','b'],0),('empty',['a','empty','b'],0),('overlapping_boundary',['a','overlap'],4)]:
 rows=[];decoded=[]
 for engine,cmd in [('gatk',java),('rust',[binary])]:
  out=w/(name+'.'+engine+'.g.vcf.gz');out.write_bytes(b'previous');args=sum((['-I',str(w/(p+'.g.vcf.gz'))] for p in parts),[]);p=subprocess.run(cmd+['GatherVcfs',*args,'-O',str(out),'--CREATE_INDEX','false'],capture_output=True);raw=out.read_bytes() if out.exists() else b'';rows.append(dict(engine=engine,exit=p.returncode,preserved=raw==b'previous'));decoded.append(gzip.decompress(raw) if p.returncode==0 else None)
 good=rows[0]['exit']==0 and rows[1]['exit']==rustcode and (decoded[0]==decoded[1] if rustcode==0 else rows[1]['preserved']);report.append(dict(case=name,results=rows,classification='exact_decoded_gvcf' if rustcode==0 else 'stricter_boundary_validation_than_block_copy',**{'pass':good}));print(name,good)
(root/'docs/bgzf-gather-copy-results.json').write_text(json.dumps(report,indent=2)+'\n');assert all(r['pass'] for r in report)
