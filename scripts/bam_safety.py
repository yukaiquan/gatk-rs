#!/usr/bin/env python3
import json,pathlib,subprocess,gzip
from bam_fixtures import I,header,bgzf,block,TEXT
root=pathlib.Path(__file__).resolve().parents[1];work=root/'tests/work/bam-safety';work.mkdir(parents=True,exist_ok=True)
b=subprocess.run([str(root/'scripts/cargo-local'),'build','--locked','--message-format=json'],capture_output=True,text=True,check=True);binary=next(json.loads(l)['executable'] for l in b.stdout.splitlines() if json.loads(l).get('executable'))
raw=header(TEXT);badcrc=bytearray(bgzf(raw));badcrc[-36]^=1
cases={'crc':bytes(badcrc),'truncated_block':bgzf(raw)[:20],'wrong_magic':bgzf(b'VCF!'+raw[4:]),'ordinary_gzip':gzip.compress(raw),'negative_text':bgzf(b'BAM\1'+I(-1)),'large_text':bgzf(b'BAM\1'+I(8*1024*1024+1)),'negative_refs':bgzf(b'BAM\1'+I(0)+I(-1)),'large_refs':bgzf(b'BAM\1'+I(0)+I(100001)),'bad_name_length':bgzf(b'BAM\1'+I(0)+I(1)+I(0)),'unterminated_name':bgzf(b'BAM\1'+I(0)+I(1)+I(2)+b'xx'+I(1)),'duplicate_refs':bgzf(header(TEXT,[('chr1',1000),('chr1',1000)])),'dictionary_disagreement':bgzf(header(TEXT,[('chr1',999)])),'zero_reference_length':bgzf(header(TEXT,[('chr1',0)])),'embedded_nul':bgzf(header(TEXT.replace('sample','sa\0mple'))),'truncated_dictionary':bgzf(raw[:-1]),'expanded_block_limit':block(b'x'*65537),'oversized_block_length':block(b'BAM\1')[:-1]}
report=[]
for name,data in cases.items():
 source=work/(name+'.bam');source.write_bytes(data);out=work/(name+'.out');out.write_bytes(b'old\n');r=subprocess.run([binary,'GetSampleName','-I',str(source),'-O',str(out)],capture_output=True,timeout=15);good=r.returncode==2 and out.read_bytes()==b'old\n' and not r.stdout;assert good,(name,r.returncode,r.stderr);report.append(dict(case=name,exit=r.returncode,output_preserved=True))
(root/'docs/bam-safety-results.json').write_text(json.dumps(report,indent=2)+'\n');print(len(report),'checks passed')
