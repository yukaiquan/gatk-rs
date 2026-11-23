#!/usr/bin/env python3
"""Synthetic-only capping comparison; does not load the historical real-read fixtures."""
import pathlib,subprocess,json,hashlib
R=pathlib.Path(__file__).resolve().parents[1];W=R/'tests/work/quality-boundary-probe';W.mkdir(exist_ok=True)
J=R/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar';assert hashlib.sha256(J.read_bytes()).hexdigest()==json.loads((R/'docs/upstream-lock.json').read_text())['local_jar_sha256']
subprocess.run(['java','-XX:-UsePerfData','-m','jdk.compiler/com.sun.tools.javac.Main','-proc:none','-cp',str(J),'-d',str(W),str(R/'tests/oracles/CallerQualityProbe.java')],check=True)
subprocess.run([R/'scripts/cargo-local','build','--release','--locked','--example','caller_quality'],check=True)
rows=[]
for pattern in [[39,40,41,40],[41,40,39,41],[39,39,41,41],[40,40,40,40]]:
 for mq in [39,40,41,42,60,255]:
  rows.append('\t'.join(['ACGT','ACGT',','.join(map(str,pattern)),','.join(['45']*4),','.join(['45']*4),str(mq),'18','true','10']))
payload='\n'.join(rows)+'\n'
a=subprocess.run(['java','-XX:-UsePerfData','-cp',str(W)+':'+str(J),'org.broadinstitute.hellbender.utils.pairhmm.CallerQualityProbe'],input=payload,text=True,capture_output=True,check=True)
b=subprocess.run([R/'target/release/examples/caller_quality'],input=payload,text=True,capture_output=True,check=True,env={'PATH':''})
x=a.stdout.splitlines();y=b.stdout.splitlines();assert len(x)==len(y)==24
for u,v in zip(x,y):assert u.split('\t')[:4]==v.split('\t')[:4]
(R/'docs/nonuniform-bq-preprocessing.json').write_text(json.dumps(dict(stage=114,synthetic_only=True,cases=24,capped_arrays_exact=True,scope='Quality arrays only; full command agreement is separately tested',input_sha256=hashlib.sha256(payload.encode()).hexdigest(),original_jar_sha256=hashlib.sha256(J.read_bytes()).hexdigest()),indent=2)+'\n')
print('24 nonuniform synthetic quality-array comparisons passed')
