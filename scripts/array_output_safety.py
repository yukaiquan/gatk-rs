#!/usr/bin/env python3
"""A table of more than 64 MiB from a long genotype array; before 0.1.9 it was refused."""
import json,pathlib,subprocess
root=pathlib.Path(__file__).resolve().parents[1];w=root/'tests/work/arrays';w.mkdir(parents=True,exist_ok=True)
b=subprocess.run([str(root/'scripts/cargo-local'),'build','--locked','--message-format=json'],cwd=root,capture_output=True,text=True,check=True)
binary=next(json.loads(l)['executable'] for l in b.stdout.splitlines() if json.loads(l).get('executable'))
v=w/'oversized.vcf';v.write_text('##fileformat=VCFv4.2\n##FORMAT=<ID=PL,Number=G,Type=Integer,Description="PL">\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts\n1\t1\t.\tA\tC\t.\tPASS\t.\tPL\t'+','.join(['99']*400000)+'\n')
out=w/'oversized.protected';out.write_bytes(b'old\n')
r=subprocess.run([binary,'VariantsToTable','-V',str(v),'-O',str(out)]+['-GF','PL']*60,capture_output=True,timeout=60)
table='\t'.join(['s.PL']*60)+'\n'+'\t'.join([','.join(['99']*400000)]*60)+'\n'
report={'case':'array_output_large','exit':r.returncode,'error':r.stderr.decode().strip(),'pass':r.returncode==0 and not r.stdout and not r.stderr and len(table)>1<<26 and out.read_bytes()==table.encode()}
(root/'docs/array-output-safety-results.json').write_text(json.dumps(report,indent=2)+'\n');print(report);assert report['pass']
