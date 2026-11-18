#!/usr/bin/env python3
"""Explicit unsupported summary inputs preserve pre-existing output."""
import json,pathlib,subprocess
root=pathlib.Path(__file__).resolve().parents[1];work=root/'tests/work/genotype-summary-safety';work.mkdir(parents=True,exist_ok=True)
b=subprocess.run([str(root/'scripts/cargo-local'),'build','--locked','--message-format=json'],cwd=root,capture_output=True,text=True,check=True);binary=next(json.loads(l)['executable'] for l in b.stdout.splitlines() if json.loads(l).get('executable'))
h='##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t'
cases={'duplicate_gt':h+'s\n1\t1\t.\tA\tC\t.\tPASS\t.\tGT:GT\t0/1:1/1\n','duplicate_samples':h+'s\ts\n1\t1\t.\tA\tC\t.\tPASS\t.\tGT\t0/1\t1/1\n','hex_gq':h+'s\n1\t1\t.\tA\tC\t.\tPASS\t.\tGT:GQ\t0/1:0x1p2\n'}
report=[]
for name,data in cases.items():
 inp=work/(name+'.vcf');inp.write_text(data);out=work/(name+'.out');out.write_bytes(b'old\n')
 p=subprocess.run([binary,'VariantsToTable','-V',str(inp),'-O',str(out),'-F','HET'],capture_output=True,timeout=20)
 report.append(dict(case=name,exit=p.returncode,output_preserved=out.read_bytes()==b'old\n',**{'pass':p.returncode==2 and not p.stdout and bool(p.stderr) and out.read_bytes()==b'old\n'}))
(root/'docs/genotype-summary-safety-results.json').write_text(json.dumps(report,indent=2)+'\n');print(report);assert all(r['pass'] for r in report)
