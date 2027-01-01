#!/usr/bin/env python3
"""Explicit unsupported inputs preserve existing output; a split table can be large."""
import json,pathlib,subprocess
root=pathlib.Path(__file__).resolve().parents[1];w=root/'tests/work/split';w.mkdir(parents=True,exist_ok=True)
b=subprocess.run([str(root/'scripts/cargo-local'),'build','--locked','--message-format=json'],cwd=root,capture_output=True,text=True,check=True)
binary=next(json.loads(l)['executable'] for l in b.stdout.splitlines() if json.loads(l).get('executable'))
h='##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n'
cases=[('mixed_missing_alt',h+'1\t1\t.\tA\tC,.\t.\tPASS\t.\n',['-F','ALT','-SMA'],2),('unsupported_allele_specific',h+'1\t1\t.\tA\tC,G\t.\tPASS\t.\n',['-F','ALT','-ASF','AC','-SMA'],1),('large_expansion',h+'1\t1\t'+('x'*(1024*1024))+'\tA\t'+','.join(f'<ALT{i}>' for i in range(65))+'\t.\tPASS\t.\n',['-F','ID','-SMA'],0)]
report=[]
for name,data,args,code in cases:
 v=w/(name+'.vcf');v.write_text(data);out=w/(name+'.protected');out.write_bytes(b'old\n')
 r=subprocess.run([binary,'VariantsToTable','-V',str(v),'-O',str(out)]+args,capture_output=True,timeout=60)
 item={'case':name,'exit':r.returncode,'error':r.stderr.decode().strip(),'pass':r.returncode==code and not r.stdout and bool(r.stderr)==bool(code) and out.read_bytes()==(b'old\n' if code else b'ID\n'+(b'x'*(1024*1024)+b'\n')*65)};report.append(item);print(name,item['pass'])
(root/'docs/split-safety-results.json').write_text(json.dumps(report,indent=2)+'\n');assert all(r['pass'] for r in report)
