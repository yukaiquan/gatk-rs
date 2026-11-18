#!/usr/bin/env python3
"""Explicit genotype subset restrictions; not claims of oracle error parity."""
import json,pathlib,subprocess
root=pathlib.Path(__file__).resolve().parents[1];w=root/'tests/work/genotype';w.mkdir(parents=True,exist_ok=True)
b=subprocess.run([str(root/'scripts/cargo-local'),'build','--locked','--message-format=json'],cwd=root,capture_output=True,text=True,check=True)
binary=next(json.loads(l)['executable'] for l in b.stdout.splitlines() if json.loads(l).get('executable'))
base=json.loads((root/'tests/genotype-cases.json').read_text())[0]['vcf']
cases=[('invalid_gl_selector',base,['-GF','GL?'],1),('duplicate_sample',base.replace('\tz sample\ta\n','\ta\ta\n'),['-GF','GT'],2),('unicode_sample',base.replace('z sample','样本'),['-GF','GT'],2),('gq_hex',base.replace('003:02','003:0x1.8p1'),['-GF','GQ'],2),('gq_invalid',base.replace('003:02','003:broken'),['-GF','GQ'],3)]
report=[]
for name,data,args,code in cases:
 v=w/(name+'.vcf');v.write_text(data);out=w/(name+'.protected');out.write_bytes(b'old\n')
 r=subprocess.run([binary,'VariantsToTable','-V',str(v),'-O',str(out)]+args,capture_output=True,timeout=30)
 item={'case':name,'exit':r.returncode,'error':r.stderr.decode().strip(),'pass':r.returncode==code and not r.stdout and bool(r.stderr) and out.read_bytes()==b'old\n'};report.append(item);print(name,item['pass'])
(root/'docs/genotype-safety-results.json').write_text(json.dumps(report,indent=2)+'\n');assert all(r['pass'] for r in report)
