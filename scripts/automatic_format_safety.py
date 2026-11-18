#!/usr/bin/env python3
"""Automatic FORMAT schema budget and output-protection subset checks."""
import json,pathlib,subprocess
r=pathlib.Path(__file__).resolve().parents[1];w=r/'tests/work/automatic-format-safety';w.mkdir(parents=True,exist_ok=True)
b=subprocess.run([str(r/'scripts/cargo-local'),'build','--locked','--message-format=json'],cwd=r,capture_output=True,text=True,check=True);binary=next(json.loads(l)['executable'] for l in b.stdout.splitlines() if json.loads(l).get('executable'))
h='##fileformat=VCFv4.2\n';cols='#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts\n';row='1\t1\t.\tA\tC\t2.5\tPASS\t.\tGT\t0/1\n';baseheader='CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER';baserow='1\t1\t.\tA\tC\t2.5\tPASS';definition='##FORMAT=<ID=GT,Number=1,Type=String,Description="gt">\n'
def meta(n):return ''.join(f'##FORMAT=<ID=X{i},Number=1,Type=String,Description="x">\n' for i in range(n))
cases=[('at_schema_limit',h+meta(4096)+cols+row,0,baseheader+''.join(f'\ts.X{i}' for i in range(4096))+'\n'+baserow+'\tNA'*4096+'\n'),('over_schema_limit',h+meta(4097)+cols+row,2,None),('unicode_sample',h+definition+cols.replace('\ts\n','\t样本\n')+row,2,None),('missing_description',h+definition.replace(',Description="gt"','')+cols+row,2,None)]
glmeta='##FORMAT=<ID=GL,Number=G,Type=Float,Description="gl">\n'
cases.append(('implicit_pl_at_schema_limit',h+glmeta+meta(4095)+cols+row.replace('GT\t0/1','GT:GL\t0/1:0,-1'),0,baseheader+'\ts.GL'+''.join(f'\ts.X{i}' for i in range(4095))+'\ts.PL\n'+baserow+'\tNA'*4096+'\t0,10\n'))
report=[]
for name,v,code,expected in cases:
 p=w/(name+'.vcf');p.write_text(v);out=w/(name+'.out');out.write_bytes(b'previous\n');q=subprocess.run([binary,'VariantsToTable','-V',str(p),'-O',str(out)],capture_output=True,timeout=30);good=q.returncode==code and not q.stdout and out.read_bytes()==(expected.encode() if expected is not None else b'previous\n');report.append(dict(case=name,exit=q.returncode,output_bytes=out.stat().st_size,**{'pass':good}));print(name,good)
(r/'docs/automatic-format-safety-results.json').write_text(json.dumps(report,indent=2)+'\n');assert all(x['pass'] for x in report)
