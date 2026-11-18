#!/usr/bin/env python3
"""Automatic-header replay bounds and output protection; Rust-specific guarantees."""
import json,pathlib,subprocess
r=pathlib.Path(__file__).resolve().parents[1];w=r/'tests/work/automatic-table-safety';w.mkdir(parents=True,exist_ok=True)
b=subprocess.run([str(r/'scripts/cargo-local'),'build','--locked','--message-format=json'],cwd=r,capture_output=True,text=True,check=True);binary=next(json.loads(l)['executable'] for l in b.stdout.splitlines() if json.loads(l).get('executable'))
h='##fileformat=VCFv4.2\n';cols='#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n';row='1\t1\t.\tA\tC\t2.5\tPASS\t.\n';outheader='CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\n';definition='##INFO=<ID=X,Number=1,Type=String,Description="x">\n';sized=h+'##comment='+('x'*(8*1024*1024-len(h+cols+'##comment=\n')))+'\n'+cols
cases=[('header_at_limit',sized+row,[],0,outheader+'1\t1\t.\tA\tC\t2.5\tPASS\n'),('header_over_limit',sized.replace('##comment=','##comment=x')+row,[],2,None),('duplicate_info',h+definition*2+cols+row,[],2,None),('missing_header',h,[],2,None),('missing_emd',h+definition+cols+row,['-EMD'],2,None),('late_bad_record',h+cols+row+row.replace('\t2.5\t','\tbroken\t'),[],3,None)]
report=[]
for name,v,args,code,expected in cases:
 p=w/(name+'.vcf');p.write_text(v);out=w/(name+'.out');out.write_bytes(b'previous\n');q=subprocess.run([binary,'VariantsToTable','-V',str(p),'-O',str(out)]+args,capture_output=True,timeout=30);good=q.returncode==code and not q.stdout and out.read_bytes()==(expected.encode() if expected is not None else b'previous\n');report.append(dict(case=name,exit=q.returncode,output_bytes=out.stat().st_size,**{'pass':good}));print(name,good)
(r/'docs/automatic-table-safety-results.json').write_text(json.dumps(report,indent=2)+'\n');assert all(x['pass'] for x in report)
