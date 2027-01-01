#!/usr/bin/env python3
"""Rust-specific wildcard resource/syntax and output protection; not oracle parity."""
import json,pathlib,subprocess
r=pathlib.Path(__file__).resolve().parents[1];w=r/'tests/work/info-wildcard-safety';w.mkdir(parents=True,exist_ok=True)
b=subprocess.run([str(r/'scripts/cargo-local'),'build','--locked','--message-format=json'],capture_output=True,text=True,cwd=r,check=True);binary=next(json.loads(l)['executable'] for l in b.stdout.splitlines() if json.loads(l).get('executable'))
h='##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n'
def row(info):return '1\t1\t.\tA\tC\t.\tPASS\t'+info+'\n'
cases=[('at_limit',row(';'.join(f'X{i}=v' for i in range(100000))),['-F','X*'],0,'X*\nv\n'),('over_limit',row(';'.join(f'X{i}=v' for i in range(100001))),['-F','X*'],2,None),('middle_star',row('X=1'),['-F','X*Y'],1,None),('genotype_star',row('X=1'),['-GF','X*'],1,None),('late_invalid',row('X=1')+row('bad:key=2'),['-F','X*'],2,None),('large_output',row('X='+('x'*(2*1024*1024))),['-F','X*']*33,0,'\t'.join(['X*']*33)+'\n'+'\t'.join(['x'*(2*1024*1024)]*33)+'\n')];report=[]
for name,body,args,code,expected in cases:
 p=w/(name+'.vcf');p.write_text(h+body);out=w/(name+'.out');out.write_bytes(b'previous\n');q=subprocess.run([binary,'VariantsToTable','-V',str(p),'-O',str(out)]+args,capture_output=True,timeout=30);good=q.returncode==code and not q.stdout and out.read_bytes()==(expected.encode() if expected is not None else b'previous\n');report.append(dict(case=name,exit=q.returncode,output_bytes=out.stat().st_size,**{'pass':good}));print(name,good)
(r/'docs/info-wildcard-safety-results.json').write_text(json.dumps(report,indent=2)+'\n');assert all(x['pass'] for x in report)
