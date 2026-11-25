#!/usr/bin/env python3
"""Approved region file regression plus pure numeric before/after production calls."""
import argparse,hashlib,json,os,pathlib,random,subprocess
R=pathlib.Path(__file__).resolve().parents[1]
p=argparse.ArgumentParser();p.add_argument('--binary',required=True);p.add_argument('--out',required=True);a=p.parse_args();B=pathlib.Path(a.binary).resolve();O=pathlib.Path(a.out).resolve();O.mkdir(parents=True,exist_ok=False)
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
def run(cmd,code=0,**kw):
 q=subprocess.run(list(map(str,cmd)),text=True,capture_output=True,**kw);assert q.returncode==code,(q.returncode,q.stdout,q.stderr);return q.stdout
F=R/'tests/work/nonref-likelihoods/balanced24/ref.fa';D=R/'tests/work/core-region-input-v3';S=[D/f'extracted{i}.gvcf' for i in range(2)]
E=json.loads((R/'docs/core-region-input-results.json').read_text());assert sha(F)==E['input_hashes'][str(F)]
for i,s in enumerate(S):
 assert sha(s)==E['extraction'][i]['sha256']
 for l in s.read_text().splitlines():
  if l.startswith('#'):continue
  f=l.split('\t');v=dict(zip(f[8].split(':'),f[9].split(':')));assert int(v['DP'])>0 and any(int(x)>0 for x in v['PL'].split(','))
def rows(p):return [s for s in p.read_text().splitlines() if not s.startswith('#')]
checks=[]
for i,order in enumerate(['SR','RS']):
 e=next(c for c in E['cases'] if c['order']==order);merged=O/(order+'.g.vcf');final=O/(order+'.vcf')
 combine=[B,'CombineGVCFs','--rust-experimental','true','--rust-region-input','true','-R',F,'-V',S[i],'-V',S[1-i],'-O',merged,'--create-output-variant-index','false']
 run(combine,cwd='/tmp',env={'PATH':''});assert rows(merged)==e['merged_rows']
 old=R/f'tests/work/region-batch-cli-v2/mixed{i}'
 baseline=json.loads((R/'docs/region-batch-cli-results.json').read_text())
 for name in ['merged.g.vcf','final.vcf']:
  recorded=next(x for x in baseline['checks'] if x['file']==f'mixed{i}/{name}')
  assert sha(old/name)==recorded['sha256']
 assert merged.read_bytes()==(old/'merged.g.vcf').read_bytes()
 for origin,input_file in [('rust',merged),('original',D/(order+'.original.g.vcf'))]:
  assert rows(input_file)==e['merged_rows']
  # Outer absent tracks stay missing; every explicit DP remains positive.
  for l in rows(input_file):
   f=l.split('\t')
   for value in f[9:]:
    if value=='./.':continue
    v=dict(zip(f[8].split(':'),value.split(':')))
    if 'DP' in v:assert int(v['DP'])>0
  dest=final if origin=='rust' else O/(order+'.original-input.vcf')
  args=[B,'GenotypeGVCFs','--rust-experimental','true','--rust-indexed-reference','true','-R',F,'-V',input_file,'-O',dest,'--create-output-variant-index','false']
  run(args,cwd='/tmp',env={'PATH':''});assert rows(dest)==e['final_rows'];assert dest.read_bytes()==(old/'final.vcf').read_bytes()
  before=sha(dest);q=subprocess.run(list(map(str,args)),cwd='/tmp',env={'PATH':''},capture_output=True);assert q.returncode!=0 and sha(dest)==before
  checks.append({'order':order,'origin':origin,'final_sha256':sha(dest)})
 checks.append({'order':order,'merged_sha256':sha(merged)})
# Compare full return values of actual production numeric functions against pre-sharing source.
OLD='b9d333e8d8dce2dac4aa5b7969c91bdf84635340'
mods=[('remap','native-gvcf-oracle/allele_remap.rs'),('proj','native-gvcf-oracle/three_allele_projection.rs'),('biallelic','examples/joint_genotype_projection_dev.rs')]
body=r'''
use std::io::{self,BufRead};fn main(){for l in io::stdin().lock().lines(){let l=l.unwrap();let f:Vec<_>=l.split_whitespace().collect();let map:Vec<usize>=f[1].split(',').map(|x|x.parse().unwrap()).collect();let p:Vec<u32>=f[2].split(',').map(|x|x.parse().unwrap()).collect();match f[0]{"P"=>match proj::project(p.try_into().unwrap(),[12,6,6,0],&map){Ok(r)=>println!("{:?}|{:?}|{:?}|{}",r.gt,r.pl,r.ad,r.gq),Err(e)=>println!("ERR {e}")},"R"=>{let target=if map[1]==1{[b'C',b'G']}else{[b'G',b'C']};println!("{:?}",remap::remap(b'C',target,[12,12,0],p.try_into().unwrap()));},_=>{let mut v=p[..3].to_vec();v.sort_unstable();let args=vec!["24".into(),v[1].min(99).to_string(),".".into(),f[2].into(),"12,12,0".into()];println!("{:?}",biallelic::project_fields_capped(&args));}}}}
'''
random.seed(834);cases=[]
for kind,maps,n in [('R',[[0,1,2,2],[0,2,1,2]],6),('P',[[0,1,2],[0,2,1],[0,1],[0,2]],10),('B',[[0,1]],6)]:
 for m in maps:
  for _ in range(60):
   values=random.sample(range(1,10000),n);values[random.randrange(3 if kind=='B' else n)]=0
   cases.append(kind+' '+','.join(map(str,m))+' '+','.join(map(str,values)))
cases+=['P 0,1 0,0,0,10,20,30,40,50,60,70','P 0,2,1 0,0,0,10,20,30,40,50,60,70','P 1,0 0,1,2,3,4,5,6,7,8,9']
text='\n'.join(cases)+'\n';outputs=[]
env=dict(os.environ,CARGO_HOME=str(R/'.cargo'),RUSTUP_HOME=str(R/'.rustup'))
for version in ['old','new']:
 declarations=''
 for name,path in mods:
  source=R/path
  if version=='old':
   source=O/(name+'.old.rs');source.write_text(run(['git','show',OLD+':'+path],cwd=R))
  declarations+='#[allow(dead_code)]\n#[path='+json.dumps(str(source))+'] mod '+name+';\n'
 source=O/(version+'.rs');source.write_text(declarations+body)
 run([R/'.cargo/bin/rustc','--edition=2024',source,'-o',O/version],env=env)
 outputs.append(run([O/version],input=text))
assert outputs[0]==outputs[1]
report={'installed_binary_sha256':sha(B),'approved_input_sha256':[sha(x) for x in S],'reference_sha256':sha(F),'file_comparisons':checks,'numeric_full_return_comparisons':len(cases),'numeric_before_commit':OLD,'numeric_result_sha256':hashlib.sha256(outputs[1].encode()).hexdigest(),'runtime_PATH':'','guards':['4 existing final outputs preserved'],'scope':'One approved positive-depth region fixture / two orders; four-allele and clipping verified numerically only, not via whole files. No artificial cohort workflow or denied script executed.'}
(O/'results.json').write_text(json.dumps(report,indent=2)+'\n');print(json.dumps(report))
