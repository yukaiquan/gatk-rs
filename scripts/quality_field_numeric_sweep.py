#!/usr/bin/env python3
"""Deterministic normal-f64 and decimal-threshold oracle sweep; no genomic input."""
import hashlib,json,math,pathlib,random,struct,subprocess,sys
r=pathlib.Path(__file__).resolve().parents[1];w=r/'tests/work/quality-field-sweep';w.mkdir(parents=True,exist_ok=True);j=r/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar';assert hashlib.file_digest(j.open('rb'),'sha256').hexdigest()==json.loads((r/'docs/upstream-lock.json').read_text())['local_jar_sha256']
b=subprocess.run([str(r/'scripts/cargo-local'),'build','--locked','--message-format=json'],cwd=r,capture_output=True,text=True,check=True);binary=next(json.loads(l)['executable'] for l in b.stdout.splitlines() if json.loads(l).get('executable'))
rng=random.Random(470032);values=[10.0**n for n in range(-300,301)]
for threshold in [0.001,1.0,1e7,1e23]:values.extend([math.nextafter(threshold,0),threshold,math.nextafter(threshold,math.inf)])
while len(values)<2661:
 x=struct.unpack('>d',struct.pack('>Q',rng.randrange(1,2047)<<52|rng.getrandbits(52)))[0];q=(x/-10.0)*-10.0
 if math.isfinite(q) and abs(q)>=sys.float_info.min:values.append(x)
p=w/'sweep.vcf';p.write_text('##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n'+''.join(f'1\t{i+1}\t.\tA\tC\t{x!r}\tPASS\t.\n' for i,x in enumerate(values)))
rows=[];texts=[]
for engine,cmd in [('gatk',['java','-XX:-UsePerfData','-jar',str(j)]),('rust',[binary])]:
 out=w/(engine+'.tsv');out.unlink(missing_ok=True);q=subprocess.run(cmd+['VariantsToTable','-V',str(p),'-O',str(out),'-F','QUAL'],capture_output=True,timeout=60);data=out.read_bytes() if out.exists() else b'';texts.append(data.decode().splitlines());rows.append(dict(engine=engine,exit=q.returncode,stdout=q.stdout.decode(),output_sha256=hashlib.sha256(data).hexdigest(),lines=len(texts[-1])))
mismatch=[dict(row=i,input=repr(values[i-1]),gatk=a,rust=b) for i,(a,b) in enumerate(zip(*texts)) if a!=b];good=all(x['exit']==0 and x['stdout']=='' and x['lines']==len(values)+1 for x in rows) and texts[0]==texts[1]
report=dict(records=len(values),seed=470032,input_sha256=hashlib.sha256(p.read_bytes()).hexdigest(),results=rows,mismatch_count=len(mismatch),first_mismatches=mismatch[:10],**{'pass':good});(r/'docs/quality-field-sweep-results.json').write_text(json.dumps(report,indent=2)+'\n');print(json.dumps(report,indent=2));assert good
