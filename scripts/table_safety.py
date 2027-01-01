#!/usr/bin/env python3
"""Explicit unsupported-input/output-protection guarantees, not parity claims."""
import gzip, json, pathlib, subprocess
root=pathlib.Path(__file__).resolve().parents[1];work=root/'tests/work/table';work.mkdir(parents=True,exist_ok=True)
b=subprocess.run([str(root/'scripts/cargo-local'),'build','--locked','--message-format=json'],capture_output=True,text=True,check=True)
binary=next(json.loads(l)['executable'] for l in b.stdout.splitlines() if json.loads(l).get('executable'))
h='##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n'
plain=work/'safety.vcf';plain.write_text(h+'1\t1\t.\tA\tT\t.\tPASS\t.\n')
zipped=work/'safety.vcf.gz';zipped.write_bytes(gzip.compress(plain.read_bytes()))
breakend=work/'breakend.vcf';breakend.write_text(h+'1\t1\t.\tA\tA]2:10]\t.\tPASS\t.\n')
cases=[('unsupported_option',plain,['--unknown'],1),('wildcard',plain,['-F','AC*X'],1),('invalid_field',plain,['-F','QUAL?'],1),('invalid_genotype_selector',plain,['-F','POS','-GF','GL?'],1),('invalid_set_rule',plain,['-F','POS','--interval-set-rule','INVALID'],1),('compressed_missing_index',zipped,['-F','POS'],2),('breakend',breakend,['-F','POS'],2)]
large=work/'large-id.vcf';large.write_text(h+'1\t1\t'+('x'*(1024*1024))+'\tA\tT\t.\tPASS\t.\n')
cases.append(('large_output',large,['-F','ID']*65,0))
report=[]
for name,source,args,code in cases:
 out=work/(name+'.protected');out.write_bytes(b'old\n')
 r=subprocess.run([binary,'VariantsToTable','-V',str(source),'-O',str(out)]+args,capture_output=True,timeout=20)
 row={'case':name,'exit':r.returncode,'error':r.stderr.decode().strip(),'pass':r.returncode==code and not r.stdout and bool(r.stderr)==bool(code) and out.read_bytes()==(b'old\n' if code else b'\t'.join([b'ID']*65)+b'\n'+b'\t'.join([b'x'*(1024*1024)]*65)+b'\n')}
 report.append(row);print(name,row['pass'])
(root/'docs/table-safety-results.json').write_text(json.dumps(report,indent=2)+'\n');assert all(r['pass'] for r in report)
