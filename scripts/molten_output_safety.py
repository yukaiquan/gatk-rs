#!/usr/bin/env python3
"""Long-format tables of more than 64 MiB, which were refused before 0.1.9."""
import json,pathlib,subprocess
root=pathlib.Path(__file__).resolve().parents[1];w=root/'tests/work/molten';w.mkdir(parents=True,exist_ok=True)
b=subprocess.run([str(root/'scripts/cargo-local'),'build','--locked','--message-format=json'],cwd=root,capture_output=True,text=True,check=True)
binary=next(json.loads(l)['executable'] for l in b.stdout.splitlines() if json.loads(l).get('executable'))
h='##fileformat=VCFv4.2\n##FORMAT=<ID=GT,Number=1,Type=String,Description="GT">\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t'+('s'*1000)+'\n'
v=w/'large-label.vcf';v.write_text(h+('1\t1\t.\tA\tC,G\t.\tPASS\t.\tGT\t0/1\n'*70000))
report=[]
for name,args,rows in [('wide_baseline',[],0),('molten_large',['--moltenize'],1),('combined_large',['--moltenize','-SMA'],2)]:
 out=w/(name+'.protected');out.write_bytes(b'old\n')
 r=subprocess.run([binary,'VariantsToTable','-V',str(v),'-O',str(out),'-GF','GT']+args,capture_output=True,timeout=60)
 good=r.returncode==0 and not r.stdout
 if rows:table='RecordID\tSample\tVariable\tValue\n'+''.join((f'{i}\t'+'s'*1000+'\tGT\tA/C\n')*rows for i in range(1,70001))
 else:table=('s'*1000)+'.GT\n'+('A/C\n'*70000)
 good=good and out.read_bytes()==table.encode()
 item={'case':name,'exit':r.returncode,'error':r.stderr.decode().strip(),'pass':good};report.append(item);print(name,good)
(root/'docs/molten-output-safety-results.json').write_text(json.dumps(report,indent=2)+'\n');assert all(r['pass'] for r in report)
