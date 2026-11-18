#!/usr/bin/env python3
"""Rust-only file/count bounds and strict parsing, with output protection."""
import gzip,json,pathlib,subprocess
root=pathlib.Path(__file__).resolve().parents[1];w=root/'tests/work/interval-list-safety';w.mkdir(parents=True,exist_ok=True);h=b'@HD\tVN:1.6\n@SQ\tSN:1\tLN:100\n';row=b'1\t10\t10\t+\tx\n'
cases={'byte_limit':(h+b'@CO\t'+b'x'*(8*1024*1024),2),'interval_limit':(h+row*100001,2),'sequence_limit':(b'@HD\tVN:1.6\n'+b''.join(f'@SQ\tSN:{i}\tLN:100\n'.encode() for i in range(100001)),2),'invalid_utf8':(h+b'\xff',2),'compressed':(gzip.compress(h+row),2),'duplicate_sequence':(h+b'@SQ\tSN:1\tLN:100\n'+row,2),'late_header':(h+row+b'@CO\tlate\n',3),'surplus_columns':(h+b'1\t10\t10\t+\tx\t'+b'extra\t'*100000+b'\n',3)}
b=subprocess.run([str(root/'scripts/cargo-local'),'build','--locked','--message-format=json'],cwd=root,capture_output=True,text=True,check=True);binary=next(json.loads(l)['executable'] for l in b.stdout.splitlines() if json.loads(l).get('executable'));source=root/'tests/work/table-interval/input.vcf.gz';report=[]
for name,(data,code) in cases.items():
 p=w/(name+'.interval_list');p.write_bytes(data)
 for command in ['CountVariants','VariantsToTable']:
  out=w/(name+'.'+command);out.write_bytes(b'old\n');extra=['-F','POS'] if command=='VariantsToTable' else [];r=subprocess.run([binary,command,'-V',str(source),'-L',str(p),'-O',str(out)]+extra,capture_output=True,timeout=20);good=r.returncode==code and not r.stdout and bool(r.stderr) and out.read_bytes()==b'old\n';report.append(dict(case=name,command=command,exit=r.returncode,output_preserved=out.read_bytes()==b'old\n',**{'pass':good}))
(root/'docs/interval-list-safety-results.json').write_text(json.dumps(report,indent=2)+'\n');print(report);assert all(x['pass'] for x in report)
