#!/usr/bin/env python3
"""Explicit derived-property rejection/output protection; not oracle parity claims."""
import json,pathlib,subprocess
root=pathlib.Path(__file__).resolve().parents[1];work=root/'tests/work/variant-properties-safety';work.mkdir(parents=True,exist_ok=True)
b=subprocess.run([str(root/'scripts/cargo-local'),'build','--locked','--message-format=json'],cwd=root,capture_output=True,text=True,check=True);binary=next(json.loads(l)['executable'] for l in b.stdout.splitlines() if json.loads(l).get('executable'))
h='##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n';good='1\t1\t.\tA\tG\t.\tPASS\t.\n'
report=[]
for name,ref,alt in [('mixed_missing','A','C,.'),('breakend','A','A]2:10]'),('single_breakend','A','.A'),('duplicate','A','C,C'),('invalid_reference','Z','C')]:
 inp=work/(name+'.vcf');inp.write_text(h+good+f'1\t2\t.\t{ref}\t{alt}\t.\tPASS\t.\n');out=work/(name+'.out');out.write_bytes(b'old\n')
 p=subprocess.run([binary,'VariantsToTable','-V',str(inp),'-O',str(out),'-F','TYPE','-F','EVENTLENGTH','-F','TRANSITION','-F','MULTI-ALLELIC'],capture_output=True,timeout=15)
 report.append(dict(case=name,exit=p.returncode,output_preserved=out.read_bytes()==b'old\n',**{'pass':p.returncode==(3 if name in ['duplicate','invalid_reference'] else 2) and p.stdout==b'' and bool(p.stderr) and out.read_bytes()==b'old\n'}))
(root/'docs/variant-properties-safety-results.json').write_text(json.dumps(report,indent=2)+'\n');print(report);assert all(r['pass'] for r in report)
