#!/usr/bin/env python3
"""Pure numeric API comparison: no VCF/BAM/Caller or historical file scripts."""
import argparse, hashlib, itertools, json, os, pathlib, random, subprocess
R=pathlib.Path(__file__).resolve().parents[1]
p=argparse.ArgumentParser();p.add_argument('--out',required=True);O=pathlib.Path(p.parse_args().out).resolve();O.mkdir(parents=True,exist_ok=False)
J=R/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar'
assert hashlib.sha256(J.read_bytes()).hexdigest()=='882e180707e0e6887885853fc486fa54098620fe9a80bdcdaaa655c7e3861365'
def run(cmd,**kw):
 q=subprocess.run(list(map(str,cmd)),text=True,capture_output=True,**kw);assert q.returncode==0,q.stderr;return q.stdout.splitlines()
java=O/'NumberGProbe.java';java.write_text('''import java.io.*;import java.util.*;import org.broadinstitute.hellbender.tools.walkers.genotyper.GenotypeIndexCalculator;
public class NumberGProbe {public static void main(String[] a)throws Exception {BufferedReader r=new BufferedReader(new InputStreamReader(System.in));String s;while((s=r.readLine())!=null){String[] f=s.split(" ");int[] m=Arrays.stream(f[1].split(",")).mapToInt(Integer::parseInt).toArray();int[] p=Arrays.stream(f[2].split(",")).mapToInt(Integer::parseInt).toArray();int[] idx=GenotypeIndexCalculator.newToOldGenotypeMap(2,m);System.out.println(Arrays.toString(Arrays.stream(idx).map(i->p[i]).toArray()));}}}''')
run(['java','-XX:-UsePerfData','-m','jdk.compiler/com.sun.tools.javac.Main','-proc:none','-cp',J,java])
rs=O/'probe.rs';rs.write_text(''.join('#[allow(dead_code)]\n#[path='+json.dumps(str(R/path))+'] mod '+name+';\n' for name,path in [('ng','src/number_g.rs'),('biallelic','examples/joint_genotype_projection_dev.rs'),('remap','native-gvcf-oracle/allele_remap.rs'),('proj','native-gvcf-oracle/three_allele_projection.rs')])+r'''
use std::io::{self,BufRead};fn main(){for l in io::stdin().lock().lines(){let l=l.unwrap();let f:Vec<_>=l.split_whitespace().collect();let map:Vec<usize>=f[1].split(',').map(|x|x.parse().unwrap()).collect();let p:Vec<u32>=f[2].split(',').map(|x|x.parse().unwrap()).collect();match f[0]{"B"=>{let mut ordered=p[..3].to_vec();ordered.sort_unstable();let args=vec!["24".into(),ordered[1].min(99).to_string(),".".into(),f[2].into(),"12,12,0".into()];let out=biallelic::project_fields_capped(&args).unwrap();let fields:Vec<_>=out.trim().split('\t').collect();println!("[{}]",fields[3]);},"P"=>{match proj::project(p.try_into().unwrap(),[12,6,6,0],&map){Ok(r)=>println!("{:?}",r.pl),Err(_)=>println!("REJECT")}},"R"=>{let target=if map[1]==1{[b'C',b'G']}else{[b'G',b'C']};println!("{:?}",remap::remap(b'C',target,[12,12,0],p.try_into().unwrap()).unwrap().1);},n=>println!("{:?}",ng::project(Some(&p),n.parse().unwrap(),&map).unwrap().unwrap())}}}
''')
env=dict(os.environ,CARGO_HOME=str(R/'.cargo'),RUSTUP_HOME=str(R/'.rustup'))
run([R/'.cargo/bin/rustc','--edition=2024',rs,'-o',O/'probe'],env=env)
random.seed(947);cases=[];kinds=[]
for n in range(2,7):
 for size in range(1,6):
  for tail in itertools.product(range(1,n),repeat=size-1):
   m=[0,*tail];pl=[random.randrange(10001) for _ in range(n*(n+1)//2)]
   cases.append(f'{n} '+','.join(map(str,m))+' '+','.join(map(str,pl)));kinds.append('generic')
for m in [[0,1,2,2],[0,2,1,2]]:
 for _ in range(50):
  pl=random.sample(range(1,10000),6);pl[random.randrange(6)]=0
  cases.append('R '+','.join(map(str,m))+' '+','.join(map(str,pl)));kinds.append('production_remap')
for m in [[0,1,2],[0,2,1],[0,1],[0,2]]:
 for _ in range(50):
  pl=random.sample(range(1,10000),10);pl[random.randrange(10)]=0
  cases.append('P '+','.join(map(str,m))+' '+','.join(map(str,pl)));kinds.append('production_projection')
for _ in range(60):
 pl=random.sample(range(1,10000),6);pl[random.randrange(3)]=0
 cases.append('B 0,1 '+','.join(map(str,pl)));kinds.append('production_biallelic')
# Explicit ties preserve the prior rejection rather than changing assignment policy.
cases+=['P 0,1 '+','.join(map(str,[0,0,0,10,20,30,40,50,60,70]))];kinds+=['production_tie_rejection']
text='\n'.join(cases)+'\n'
j=run(['java','-XX:-UsePerfData','-cp',str(J)+os.pathsep+str(O),'NumberGProbe'],input=text)
r=run([O/'probe'],input=text);assert len(j)==len(r)==len(cases)
for c,kind,a,b in zip(cases,kinds,j,r):
 expected=json.loads(a)
 if kind in ('production_projection','production_tie_rejection'):
  low=min(expected);expected=[x-low for x in expected]
  if expected.count(0)!=1:assert b=='REJECT',(c,a,b);continue
 assert json.loads(b)==expected,(c,a,b)
report={'source':'https://github.com/broadinstitute/gatk/blob/0cde69eed30339f5978cbb1ac6e5cf3662f9e1f8/src/main/java/org/broadinstitute/hellbender/tools/walkers/genotyper/GenotypeIndexCalculator.java','api':'newToOldGenotypeMap(2, mapping)','jar_sha256':hashlib.sha256(J.read_bytes()).hexdigest(),'cases':len(cases),'groups':{k:kinds.count(k) for k in sorted(set(kinds))},'numeric_inputs_sha256':hashlib.sha256(text.encode()).hexdigest(),'original_outputs_sha256':hashlib.sha256(('\n'.join(j)+'\n').encode()).hexdigest(),'rust_outputs_sha256':hashlib.sha256(('\n'.join(r)+'\n').encode()).hexdigest(),'scope':'Pure integer indices and PL arrays only; production wrappers tested numerically; no whole-file genotype regression executed.'}
(O/'results.json').write_text(json.dumps(report,indent=2)+'\n');print(json.dumps(report))
