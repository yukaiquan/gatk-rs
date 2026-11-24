#!/usr/bin/env python3
"""Edited diagnostic producer copies: reference likelihood/depth interactions, not native evidence."""
import argparse,hashlib,json,pathlib,subprocess
R=pathlib.Path(__file__).resolve().parents[1];p=argparse.ArgumentParser();p.add_argument('--out',required=True,type=pathlib.Path);a=p.parse_args();O=a.out.resolve();O.mkdir(parents=True,exist_ok=False)
F=R/'tests/work/cohort-distinct-native';J=R/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar';PIN='882e180707e0e6887885853fc486fa54098620fe9a80bdcdaaa655c7e3861365';assert hashlib.sha256(J.read_bytes()).hexdigest()==PIN
EX=R/'target/debug/examples/native_cohort_distinct_joint_dev'
def run(cmd,env=None):return subprocess.run(list(map(str,cmd)),capture_output=True,text=True,env=env,timeout=120)
def ok(cmd,env=None):
 r=run(cmd,env);assert r.returncode==0,(cmd,r.stderr[-3000:]);return r.stdout
def java(tool,d,*args):ok(['java','-XX:-UsePerfData','-Xmx512m','-jar',J,tool,'-R',d/'ref.fa',*args])
def rows(p):return [l for l in p.read_text().splitlines() if not l.startswith('#')]
manifest=json.loads((F/'prepared.json').read_text());results=[];refusals=[]
for name,c in manifest.items():
 d=F/name;names=c['samples'];original={n:(d/n).read_bytes() for n in c['hashes']}
 for kind in ['weak-reference','min-depth','zero-depth','flat-reference']:
  out=O/(name+'-'+kind);out.mkdir();inputs=[]
  for sample in names:
   source=d/(sample+'.g.vcf')
   if sample in c['contributors']:inputs.append(source);continue
   lines=[]
   for line in source.read_text().splitlines():
    if not line.startswith('#'):
     f=line.split('\t');end=int(f[7][4:]) if f[7].startswith('END=') else int(f[1])
     if int(f[1])<=451<=end:
      keys=f[8].split(':');v=dict(zip(keys,f[9].split(':')))
      if kind=='weak-reference':v['GQ']='1';v['PL']='0,1,2'
      if kind=='min-depth':v['MIN_DP']='1'
      if kind=='zero-depth':v['MIN_DP']='0';v['GQ']='0';v['PL']='0,0,0'
      if kind=='flat-reference':v['GQ']='0';v['PL']='0,0,0'
      f[9]=':'.join(v[k] for k in keys);line='\t'.join(f)
    lines.append(line)
   path=out/(sample+'.g.vcf');path.write_text('\n'.join(lines)+'\n');inputs.append(path)
  final=out/'rust.vcf'
  if kind in ['zero-depth','flat-reference']:
   before={str(p):p.read_bytes() for p in out.iterdir()};r=run([EX,'joint',d/'ref.fa',final,*inputs],{'PATH':''});assert r.returncode==2 and before=={str(p):p.read_bytes() for p in out.iterdir()},(name,kind,r.stderr);refusals.append(dict(case=name+'-'+kind,error=r.stderr));continue
  merged=out/'original.g.vcf';gold=out/'original.vcf'
  java('CombineGVCFs',d,*[v for x in inputs for v in ['-V',x]],'-O',merged);java('GenotypeGVCFs',d,'-V',merged,'-O',gold)
  ok([EX,'joint',d/'ref.fa',final,*inputs],{'PATH':''});assert rows(final)==rows(gold),(name,kind,rows(final),rows(gold))
  results.append(dict(case=name+'-'+kind,original_rows=rows(gold),rust_rows=rows(final),source_sha256={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in inputs}))
 for n,b in original.items():assert (d/n).read_bytes()==b
(O/'verification.json').write_text(json.dumps(dict(jar_sha256=PIN,diagnostics=results,refusals=refusals,scope='deliberately edited reference records, separate from unchanged native positives'),indent=2)+'\n');print('PASS',len(results),'reference diagnostics;',len(refusals),'reference refusals')
