#!/usr/bin/env python3
"""Unsupported selectors, and a table of more than 64 MiB, for textual FORMAT export."""
import json,pathlib,subprocess
root=pathlib.Path(__file__).resolve().parents[1];w=root/'tests/work/custom-format-safety';w.mkdir(parents=True,exist_ok=True)
b=subprocess.run([str(root/'scripts/cargo-local'),'build','--locked','--message-format=json'],cwd=root,capture_output=True,text=True,check=True);binary=next(json.loads(l)['executable'] for l in b.stdout.splitlines() if json.loads(l).get('executable'))
p=w/'input.vcf';p.write_text('##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts\n1\t1\t.\tA\tC\t.\tPASS\t.\tGT:X\t0/1:'+('x'*(2*1024*1024))+'\n');report=[]
for name,args,code in [('wildcard',['-GF','X*'],1),('invalid_gl_selector',['-GF','GL?'],1),('invalid_key',['-GF','X/Y'],1),('large_output',['-GF','X']*33,0)]:
 out=w/(name+'.out');out.write_bytes(b'old\n');r=subprocess.run([binary,'VariantsToTable','-V',str(p),'-O',str(out)]+args,capture_output=True,timeout=25);expected='old\n' if code else '\t'.join(['s.X']*33)+'\n'+'\t'.join(['x'*(2*1024*1024)]*33)+'\n';good=r.returncode==code and not r.stdout and bool(r.stderr)==bool(code) and out.read_bytes()==expected.encode();report.append(dict(case=name,exit=r.returncode,output_preserved=out.read_bytes()==b'old\n',**{'pass':good}))
(root/'docs/custom-format-safety-results.json').write_text(json.dumps(report,indent=2)+'\n');print(report);assert all(x['pass'] for x in report)
