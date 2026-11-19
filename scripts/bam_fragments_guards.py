#!/usr/bin/env python3
"""Independent strict-domain and exact key-budget checks for the fragment diagnostic."""
import pathlib,struct,subprocess,json
from bam_fixtures import header,record,bgzf
R=pathlib.Path(__file__).resolve().parents[1];W=R/'tests/work/bam-fragments-guards';W.mkdir(parents=True,exist_ok=True)
b=R/'target/release/examples/bam_fragments';bam=W/'reads.bam'
h=header('@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:syn\tLN:1000\n@RG\tID:r\tSM:sample\n',(('syn',1000),))
def rec(name='pair',pos=100,mate=110,role=1,cigar=((25,0),),ref=0):
 d=bytearray(record(name=name,flag=99 if role==1 else 147,pos=pos,ref=ref,seq='A'*25,cigar=cigar));struct.pack_into('<ii',d,24,0,mate);return bytes(d)
def invoke(raw):
 bam.write_bytes(bgzf(raw));before=bam.read_bytes();p=subprocess.run([b,bam,'syn','101','135'],cwd=R,text=True,capture_output=True,timeout=30);assert bam.read_bytes()==before;return p
for data,reason in [(rec(cigar=((10,0),(1,1),(14,0))),'single-M'),(rec(pos=990),'single-M'),(rec(ref=-1,pos=-1),'single-M')]:
 p=invoke(h+data);assert p.returncode==2 and not p.stdout and reason in p.stderr,p
raw=h+b''.join(rec(name=f'p{i:04}') for i in range(4096))+rec(name='p0000',pos=110,mate=100,role=2)
p=invoke(raw);assert p.returncode==0 and len(p.stdout.splitlines())==4096 and sum(s.startswith('P\t') for s in p.stdout.splitlines())==1
p=invoke(h+b''.join(rec(name=f'p{i:04}') for i in range(4097)));assert p.returncode==2 and not p.stdout and 'pair storage budget' in p.stderr
summary={'strict_domain_rejections':3,'exact_4096_keys_with_late_existing_mate':True,'key_budget_overflow_no_stdout':True}
(R/'docs/bam-fragments-guards.json').write_text(json.dumps(summary,indent=2)+'\n');print(json.dumps(summary))
