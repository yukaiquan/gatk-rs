"""Replay retained local acceptance commands; no oracle used in Rust calculation."""
import argparse,hashlib,json,os,subprocess
from pathlib import Path
p=argparse.ArgumentParser();p.add_argument('--root',type=Path,required=True);p.add_argument('--binary',type=Path,required=True);p.add_argument('--output',type=Path,required=True);a=p.parse_args()
root=a.root.resolve();binary=a.binary.resolve();out=a.output.resolve();out.mkdir(exist_ok=False);results=[]
cases=['bounded-genotype-old-three','bounded-genotype-old-five','bounded-genotype-old-eight','bounded-genotype-six-final','bounded-genotype-twelve-final','weak-single-6','weak-single-12','multi-contributor-combine-6-final','multi-contributor-combine-12-final']
for case in cases:
 r=json.loads((root/'evidence'/case/'results.json').read_text());assert r['complete'];mapping={}
 for label,original in r['commands'].items():
  positive=label.endswith(('-Rust-Combine','-Rust-Genotype'))
  negative=case.startswith('multi-contributor') and label in r.get('negative',{}) and label!='existing-output'
  if not (positive or negative):continue
  cmd=original.copy();cmd[0]=str(binary);old=cmd[cmd.index('-O')+1];dest=out/(hashlib.sha256((case+label).encode()).hexdigest()[:16]+'-'+Path(old).name);cmd=[mapping.get(x,x) for x in cmd];cmd[cmd.index('-O')+1]=str(dest)
  q=subprocess.run(cmd,text=True,capture_output=True,env=os.environ|{'PATH':''})
  if positive:
   assert q.returncode==0,(case,label,q.stderr);assert dest.read_bytes()==Path(old).read_bytes(),(case,label);mapping[old]=str(dest)
  else:assert q.returncode!=0 and not dest.exists(),(case,label)
  results.append({'case':case,'label':label,'command':cmd,'code':q.returncode,'equal_full_file':positive,'error':q.stderr.strip() if q.returncode else None})
 if case.startswith('multi-contributor'):
  for label,original in r['commands'].items():
   if not label.endswith('-Rust-Combine'):continue
   cmd=[str(binary),'GenotypeGVCFs','-R',original[original.index('-R')+1],'-V',str(root/'evidence'/case/(label.removesuffix('-Rust-Combine')+'.Broad.g.vcf')),'-O',str(out/(case+'-'+label+'-Broad-input.vcf')),'--create-output-variant-index','false','--rust-experimental','true','--rust-input-mode','rust-pair','--rust-cohort-size',str(r['sample_count'])]
   q=subprocess.run(cmd,text=True,capture_output=True,env=os.environ|{'PATH':''});assert q.returncode and not Path(cmd[cmd.index('-O')+1]).exists();results.append({'case':case,'label':'Broad-Genotype-first-blocker','command':cmd,'code':q.returncode,'error':q.stderr.strip()})
report={'binary_sha256':hashlib.sha256(binary.read_bytes()).hexdigest(),'runs':results};(out/'results.json').write_text(json.dumps(report,indent=2));print('passed',len(results),'positive',sum(x.get('equal_full_file',False) for x in results));print([x['error'] for x in results if x['label']=='Broad-Genotype-first-blocker'])
