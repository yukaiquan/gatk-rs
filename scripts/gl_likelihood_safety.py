#!/usr/bin/env python3
"""Rust-specific GL resource and output-preservation checks; not oracle parity claims."""
import json,pathlib,subprocess
root=pathlib.Path(__file__).resolve().parents[1];w=root/'tests/work/gl-likelihood-safety';w.mkdir(parents=True,exist_ok=True)
b=subprocess.run([str(root/'scripts/cargo-local'),'build','--locked','--message-format=json'],capture_output=True,text=True,cwd=root,check=True);binary=next(json.loads(l)['executable'] for l in b.stdout.splitlines() if json.loads(l).get('executable'))
h='##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts\n'
def row(v,fmt='GT:GL'):return '1\t1\t.\tA\tC\t.\tPASS\t.\t'+fmt+'\t0/1:'+v+'\n'
cases=[('at_limit',row(','.join(['0']*100000)),['-GF','PL'],0,'s.PL\n'+','.join(['0']*100000)+'\n'),('over_limit',row(','.join(['0']*100001)),['-GF','PL'],2,None),('invalid_gl_selector',row('0,-1'),['-GF','GL?'],1,None),('late_invalid',row('0,-1')+row('bad'),['-GF','PL'],3,None),('prior_pl_skips_large_gl',row('1,2:'+','.join(['0']*100001),'GT:PL:GL'),['-GF','PL'],0,'s.PL\n1,2\n')];report=[]
for name,body,args,code,expected in cases:
 p=w/(name+'.vcf');p.write_text(h+body);out=w/(name+'.out');out.write_bytes(b'previous\n');r=subprocess.run([binary,'VariantsToTable','-V',str(p),'-O',str(out)]+args,capture_output=True,timeout=30);good=r.returncode==code and not r.stdout and out.read_bytes()==(expected.encode() if expected is not None else b'previous\n');report.append(dict(case=name,exit=r.returncode,output_bytes=out.stat().st_size,**{'pass':good}));print(name,good)
(root/'docs/gl-likelihood-safety-results.json').write_text(json.dumps(report,indent=2)+'\n');assert all(x['pass'] for x in report)
