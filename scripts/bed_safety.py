#!/usr/bin/env python3
import pathlib,json,subprocess,gzip
root=pathlib.Path(__file__).resolve().parents[1];work=root/'tests/work/bed_safety';work.mkdir(exist_ok=True)
source=root/'tests/work/interval/input.vcf.gz';binary=root/'target/release/gatk-rust'
cases=[('missing.bed',None,2),('compressed.bed.gz',gzip.compress(b'1\t9\t10\n'),2),('utf8.bed',b'\xff\n',2),('blocks.bed',b'1\t9\t10\tn\t0\t+\t9\t10\t0\t1\t1\t0\n',2),('list.interval_list',b'1\t10\t10\n',3),('late_error.bed',b'1\t9\t10\n1\t20\t10\n',2),('large.bed',b' '*(8*1024*1024+1),2),('many.bed',b'1\t9\t10\n'*100001,2)]
report=[]
for name,data,code in cases:
 path=work/name;path.unlink(missing_ok=True)
 if data is not None:path.write_bytes(data)
 out=work/(name+'.out');out.write_bytes(b'previous\n')
 r=subprocess.run([str(binary),'CountVariants','-V',str(source),'-L',str(path),'-O',str(out)],capture_output=True,timeout=30)
 ok=r.returncode==code and not r.stdout and out.read_bytes()==b'previous\n'
 report.append({'case':name,'exit':r.returncode,'no_stdout':not bool(r.stdout),'output_preserved':out.read_bytes()==b'previous\n','pass':ok});print(name,ok,flush=True)
(root/'docs/bed-safety-results.json').write_text(json.dumps(report,indent=2)+'\n');assert all(r['pass'] for r in report)
