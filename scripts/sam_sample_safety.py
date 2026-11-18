#!/usr/bin/env python3
"""Rust-only documented unsupported-format/header limits and output protection."""
import gzip,json,pathlib,subprocess
root=pathlib.Path(__file__).resolve().parents[1];work=root/'tests/work/sam-safety';work.mkdir(parents=True,exist_ok=True)
b=subprocess.run([str(root/'scripts/cargo-local'),'build','--locked','--message-format=json'],cwd=root,capture_output=True,text=True,check=True);binary=next(json.loads(l)['executable'] for l in b.stdout.splitlines() if json.loads(l).get('executable'))
valid=b'@HD\tVN:1.6\n@RG\tID:a\tSM:X\n'
cases={'gzip':gzip.compress(valid),'bam_magic':b'BAM\x01\x00\x00\x00\x00','cram_magic':b'CRAM\x03\x00','header_limit':b'@CO\t'+b'x'*(8*1024*1024)+b'\n'+valid,'invalid_utf8':b'@RG\tID:a\tSM:\xff\n','bad_tag':b'@RG\tID:a\tSM:X\tinvalid\n','bad_sq':b'@SQ\tSN:1\tLN:-1\n'+valid,'unknown_header':b'@XX\tID:a\n'+valid}
report=[]
for name,data in cases.items():
 inp=work/(name+'.sam');inp.write_bytes(data);out=work/(name+'.out');out.write_bytes(b'old\n')
 p=subprocess.run([binary,'GetSampleName','-I',str(inp),'-O',str(out)],capture_output=True,timeout=15)
 report.append(dict(case=name,exit=p.returncode,output_preserved=out.read_bytes()==b'old\n',**{'pass':p.returncode==2 and p.stdout==b'' and bool(p.stderr) and out.read_bytes()==b'old\n'}))
(root/'docs/sam-sample-safety-results.json').write_text(json.dumps(report,indent=2)+'\n');print(report);assert all(r['pass'] for r in report)
