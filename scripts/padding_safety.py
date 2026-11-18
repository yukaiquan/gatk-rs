#!/usr/bin/env python3
import pathlib,subprocess,json
root=pathlib.Path(__file__).resolve().parents[1];work=root/'tests/work/padding';work.mkdir(exist_ok=True)
source=root/'tests/work/interval/input.vcf.gz'
cases=[('missing_value',['-L','1:10-10','-ip'],1),('duplicate',['-L','1:10-10','-ip','1','--interval-padding','2'],1),('duplicate_exclusion_padding',['-L','1:10-10','-ixp','1','--interval-exclusion-padding','2'],1)]
r=[]
for name,args,code in cases:
 out=work/(name+'.safe');out.write_bytes(b'previous\n')
 p=subprocess.run([str(root/'target/release/gatk-rust'),'CountVariants','-V',str(source),'-O',str(out)]+args,capture_output=True,timeout=30)
 r.append({'case':name,'exit':p.returncode,'no_stdout':not bool(p.stdout),'preserved':out.read_bytes()==b'previous\n','pass':p.returncode==code and not p.stdout and out.read_bytes()==b'previous\n'})
(root/'docs/padding-safety-results.json').write_text(json.dumps(r,indent=2)+'\n');assert all(x['pass'] for x in r);print('3 padding argument rejection/protection checks passed')
