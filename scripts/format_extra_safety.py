#!/usr/bin/env python3
"""Filter token bound and staged output protection; not upstream limit claims."""
import json,pathlib,subprocess
root=pathlib.Path(__file__).resolve().parents[1];w=root/'tests/work/format-extra-safety';w.mkdir(parents=True,exist_ok=True)
b=subprocess.run([str(root/'scripts/cargo-local'),'build','--locked','--message-format=json'],cwd=root,capture_output=True,text=True,check=True);binary=next(json.loads(l)['executable'] for l in b.stdout.splitlines() if json.loads(l).get('executable'))
h='##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts\n';report=[]
for n in [10000,10001]:
 p=w/(str(n)+'.vcf');p.write_text(h+'1\t1\t.\tA\tC\t.\tPASS\t.\tGT:FT\t0/1:'+(';'.join(['Low']*n))+'\n');out=w/(str(n)+'.out');out.write_bytes(b'old\n');r=subprocess.run([binary,'VariantsToTable','-V',str(p),'-O',str(out),'-GF','FT'],capture_output=True,timeout=20);expected=('s.FT\n'+';'.join(['Low']*n)+'\n').encode() if n==10000 else b'old\n';good=r.returncode==(0 if n==10000 else 2) and not r.stdout and out.read_bytes()==expected;report.append(dict(case='tokens_'+str(n),exit=r.returncode,output_preserved=out.read_bytes()==b'old\n',**{'pass':good}))
p=w/'late.vcf';p.write_text(h+'1\t1\t.\tA\tC\t.\tPASS\t.\tGT:FT\t0/1:Low\n1\t2\t.\tA\tC\t.\tPASS\t.\tGT:FT\t0/1:0\n');out=w/'late.out';out.write_bytes(b'old\n');r=subprocess.run([binary,'VariantsToTable','-V',str(p),'-O',str(out),'-GF','FT'],capture_output=True);report.append(dict(case='late_invalid_ft',exit=r.returncode,output_preserved=out.read_bytes()==b'old\n',**{'pass':r.returncode==3 and not r.stdout and out.read_bytes()==b'old\n'}))
(root/'docs/format-extra-safety-results.json').write_text(json.dumps(report,indent=2)+'\n');print(report);assert all(x['pass'] for x in report)
