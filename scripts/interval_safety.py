#!/usr/bin/env python3
"""Rust rejection/output-protection tests; run after interval_differential.py."""
import gzip,json,pathlib,struct,subprocess,zlib
root=pathlib.Path(__file__).resolve().parents[1];work=root/'tests/work/interval';source=work/'input.vcf.gz'
raw=gzip.decompress(source.read_bytes());index=pathlib.Path(str(source)+'.tbi').read_bytes()
def block(data):
 c=zlib.compressobj(wbits=-15);b=c.compress(data)+c.flush();return bytes.fromhex('1f8b08040000000000ff060042430200')+struct.pack('<H',len(b)+25)+b+struct.pack('<II',zlib.crc32(data),len(data))
def bgzf(data):return block(data)+block(b'')
cases=[
 ('unsupported_intersection',source.read_bytes(),index,['-L','1:1-10','-L','1:20-30','--interval-set-rule','INTERSECTION'],1),
 ('extension',source.read_bytes(),index,['-L','1:1-10','--rust-allow-unindexed-compressed'],2),
 ('single_position_shorthand',source.read_bytes(),index,['-L','1:10'],2),
 ('missing_bed_file',source.read_bytes(),index,['-L','regions.bed'],2),
 ('plain_missing_index',raw,index,['-L','1:1-10'],2),
 ('ordinary_gzip',gzip.compress(raw,mtime=0),index,['-L','1:1-10'],2),
 ('missing_index',source.read_bytes(),None,['-L','1:1-10'],2),
 ('corrupt_index',source.read_bytes(),b'junk',['-L','1:1-10'],3),
 ('truncated_stream',source.read_bytes()[:-35],index,['-L','1:1-10'],3),
 ('duplicate_end',bgzf(raw.replace(b'END=40',b'END=40;END=39')),index,['-L','1:35-35'],3),
 ('invalid_outside_interval',bgzf(raw.replace(b'2\t10\t.',b'2\txyz\t.')),index,['-L','1:10-10'],3),
 ('missing_dictionary',bgzf(b'\n'.join(x for x in raw.split(b'\n') if not x.startswith(b'##contig='))),index,['-L','1:10-10'],2),
]
report=[]
for name,data,tbi,args,expected in cases:
 args=args+['-L','1:50-50']
 f=work/(name+'.vcf.gz');f.write_bytes(data);ip=pathlib.Path(str(f)+'.tbi');ip.unlink(missing_ok=True)
 if tbi is not None:ip.write_bytes(tbi)
 output=work/(name+'.preserve.txt');output.write_bytes(b'previous\n')
 r=subprocess.run([str(root/'target/release/gatk-rust'),'CountVariants','-V',str(f),'-O',str(output)]+args,capture_output=True,timeout=30)
 ok=r.returncode==expected and not r.stdout and output.read_bytes()==b'previous\n'
 report.append({'case':name,'additional_interval':'1:50-50','exit':r.returncode,'expected_exit':expected,'output_unchanged':output.read_bytes()==b'previous\n','no_stdout':not bool(r.stdout),'pass':ok});print(name,ok,flush=True)
(root/'docs/interval-safety-results.json').write_text(json.dumps(report,indent=2)+'\n')
assert all(r['pass'] for r in report),report
