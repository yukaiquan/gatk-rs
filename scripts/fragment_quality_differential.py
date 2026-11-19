#!/usr/bin/env python3
"""Synthetic explicit mate quality adjustment against fixed original FragmentUtils."""
import hashlib,json,pathlib,random,subprocess
R=pathlib.Path(__file__).resolve().parents[1];W=R/'tests/work/fragment-quality';W.mkdir(parents=True,exist_ok=True)
J=R/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar';assert hashlib.sha256(J.read_bytes()).hexdigest()==json.loads((R/'docs/upstream-lock.json').read_text())['local_jar_sha256']
def proc(cmd,data=None):return subprocess.run(list(map(str,cmd)),cwd=R,input=data,text=True,capture_output=True,timeout=240)
def run(cmd,data=None):
 p=proc(cmd,data)
 if p.returncode:raise RuntimeError(p.stderr[-3000:])
 return p.stdout
run(['java','-XX:-UsePerfData','-m','jdk.compiler/com.sun.tools.javac.Main','-proc:none','-cp',J,'-d',W,R/'tests/oracles/FragmentQualityProbe.java'])
b=run([R/'scripts/cargo-local','build','--release','--locked','--example','fragment_quality','--message-format=json']);binary=next(x['executable'] for x in map(json.loads,b.splitlines()) if x.get('executable'))
rng=random.Random(8047);rows=[]
def mate(start,seq,contig='syn',name='pair'):
 return [name,contig,str(start),str(len(seq))+'M',seq]+[','.join(str(rng.choice([0,1,10,19,20,21,30,60,93])) for _ in seq) for _ in range(3)]
# Explicit aligned geometry: no overlap, one-base touch, full, contained, shifted and reversed input.
for a,b,na,nb in [(100,125,25,25),(100,124,25,25),(100,100,25,25),(100,105,25,8),(105,100,8,25),(100,110,25,25),(2147483640,2147483641,7,6)]:
 for conflict in ['true','false']:
  for cap in ['.','0','10','20','93']:
   for indel in ['.','0','30']:
    for bases in [('A','A'),('A','C'),('N','N')]:
     rows.append(mate(a,bases[0]*na)+mate(b,bases[1]*nb)+[conflict,cap,indel])
for i in range(300):
 a=rng.randint(1,150);b=rng.randint(1,150);na=rng.randint(1,50);nb=rng.randint(1,50)
 rows.append(mate(a,''.join(rng.choices('ACGTN',k=na)))+mate(b,''.join(rng.choices('ACGTN',k=nb)),contig='other' if i%5==0 else 'syn')+[rng.choice(['true','false']),rng.choice(['.','0','20','60']),rng.choice(['.','0','15','40'])])
payload='\n'.join('\t'.join(r) for r in rows)+'\n';expected=run(['java','-XX:-UsePerfData','-Xmx512m','-cp',f'{W}:{J}','org.broadinstitute.hellbender.utils.fragments.FragmentQualityProbe'],payload);actual=run([binary],payload);assert actual==expected
# Swapping explicit mate order must swap result arrays, including equal-start cases.
swapped='\n'.join('\t'.join(r[8:16]+r[:8]+r[16:]) for r in rows)+'\n';swap=run([binary],swapped).splitlines()
for a,b in zip(actual.splitlines(),swap):
 f=a.split('\t');assert b.split('\t')==f[3:]+f[:3]
valid=rows[0];bad=[]
for col,value in [(0,'different'),(2,'0'),(2,'2147483647'),(3,'12M1I12M'),(3,'25='),(4,'X'+valid[4][1:]),(5,'255'),(5,','.join(['255']*len(valid[4]))),(7,','.join(['94']*len(valid[4]))),(6,'1'),(16,'invalid'),(17,'94'),(18,'255')]:
 r=valid.copy();r[col]=value;bad.append(r)
for r in bad:
 p=proc([binary],'\t'.join(valid)+'\n'+'\t'.join(r)+'\n');assert p.returncode==2 and not p.stdout
summary={'stage':80,'original_profiles':len(rows),'both_orientations_checked_by_oracle':True,'exact_quality_arrays':True,'input_order_symmetry_profiles':len(rows),'late_failure_no_stdout_cases':len(bad),'input_sha256':hashlib.sha256(payload.encode()).hexdigest(),'scope':'known explicit single-M pairs, base and explicit indel quality adjustment only; no BAM pairing or caller integration'}
(R/'docs/fragment-quality-results.json').write_text(json.dumps(summary,indent=2)+'\n');print(json.dumps(summary,indent=2))
