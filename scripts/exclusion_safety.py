#!/usr/bin/env python3
"""Exclusion-only selection must not bypass index requirements or output protection."""
import json,pathlib,subprocess,gzip
root=pathlib.Path(__file__).resolve().parents[1];w=root/'tests/work/exclusion-safety';w.mkdir(parents=True,exist_ok=True)
data=json.loads((root/'tests/table-interval-cases.json').read_text())['vcf'].encode();plain=w/'input.vcf';plain.write_bytes(data);pathlib.Path(str(plain)+'.idx').unlink(missing_ok=True);compressed=w/'input.vcf.gz';compressed.write_bytes(gzip.compress(data))
b=subprocess.run([str(root/'scripts/cargo-local'),'build','--locked','--message-format=json'],cwd=root,capture_output=True,text=True,check=True);binary=next(json.loads(l)['executable'] for l in b.stdout.splitlines() if json.loads(l).get('executable'));report=[]
for name,command,source,extra in [('count_no_index','CountVariants',plain,[]),('table_no_index','VariantsToTable',plain,['-F','POS']),('unindexed_extension','CountVariants',compressed,['--rust-allow-unindexed-compressed'])]:
 out=w/(name+'.out');out.write_bytes(b'old\n');r=subprocess.run([binary,command,'-V',str(source),'-XL','2','-O',str(out)]+extra,capture_output=True,timeout=20);good=r.returncode==2 and not r.stdout and bool(r.stderr) and out.read_bytes()==b'old\n';report.append(dict(case=name,exit=r.returncode,output_preserved=out.read_bytes()==b'old\n',**{'pass':good}))
(root/'docs/exclusion-safety-results.json').write_text(json.dumps(report,indent=2)+'\n');print(report);assert all(x['pass'] for x in report)
