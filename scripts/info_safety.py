#!/usr/bin/env python3
"""Rust-only explicit subset boundaries and destination protection, not oracle parity."""
import json,pathlib,subprocess
root=pathlib.Path(__file__).resolve().parents[1];work=root/'tests/work/info';work.mkdir(parents=True,exist_ok=True)
b=subprocess.run([str(root/'scripts/cargo-local'),'build','--locked','--message-format=json'],cwd=root,capture_output=True,text=True,check=True)
binary=next(json.loads(l)['executable'] for l in b.stdout.splitlines() if json.loads(l).get('executable'))
base='##fileformat=VCFv4.2\n';definition='##INFO=<ID=X,Number=1,Type=String,Description="x">\n';columns='#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n';row='1\t1\t.\tA\tT\t.\tPASS\tX=1\n'
cases=[('duplicate_schema',definition*2,row,['-F','X'],2),('invalid_number',definition.replace('Number=1','Number=no'),row,['-F','X'],2),('unclosed_quote',definition.replace('"x"','"x'),row,['-F','X'],2),('flag_number',definition.replace('String','Flag'),row,['-F','X'],2),('wildcard',definition,row,['-F','X*Y'],1),('invalid_selector',definition,row,['-F','QUAL?'],1),('bad_key',definition,row.replace('X=1','bad:key=1'),['-F','X'],2),('schema_limit',''.join(definition.replace('ID=X',f'ID=X{i}') for i in range(4097)),row,['-F','X'],2)]
report=[]
for name,meta,record,args,code in cases:
 v=work/('safety-'+name+'.vcf');v.write_text(base+meta+columns+record)
 out=work/('safety-'+name+'.tsv');out.write_bytes(b'old\n')
 r=subprocess.run([binary,'VariantsToTable','-V',str(v),'-O',str(out)]+args,capture_output=True,timeout=30)
 item={'case':name,'exit':r.returncode,'error':r.stderr.decode().strip(),'pass':r.returncode==code and not r.stdout and bool(r.stderr) and out.read_bytes()==b'old\n'}
 report.append(item);print(name,item['pass'])
(root/'docs/info-safety-results.json').write_text(json.dumps(report,indent=2)+'\n');assert all(r['pass'] for r in report)
