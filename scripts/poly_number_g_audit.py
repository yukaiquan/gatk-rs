#!/usr/bin/env python3
"""Pure numerical ploidy API audit; no biological input files."""
import argparse,hashlib,itertools,json,os,pathlib,subprocess
R=pathlib.Path(__file__).resolve().parents[1]
p=argparse.ArgumentParser();p.add_argument('--out',required=True);O=pathlib.Path(p.parse_args().out).resolve();O.mkdir(parents=True,exist_ok=False)
J=R/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar';sha=hashlib.sha256(J.read_bytes()).hexdigest();assert sha=='882e180707e0e6887885853fc486fa54098620fe9a80bdcdaaa655c7e3861365'
def run(cmd,**kw):
 q=subprocess.run(list(map(str,cmd)),text=True,capture_output=True,**kw);assert q.returncode==0,q.stderr;return q.stdout
java=O/'PolyProbe.java';java.write_text('''import java.io.*;import java.util.*;import org.broadinstitute.hellbender.tools.walkers.genotyper.GenotypeIndexCalculator;public class PolyProbe{public static void main(String[]args)throws Exception{BufferedReader r=new BufferedReader(new InputStreamReader(System.in));String l;while((l=r.readLine())!=null){String[]f=l.split(" ");int p=Integer.parseInt(f[1]),n=Integer.parseInt(f[2]);int[] a=Arrays.stream(f[3].split(",")).mapToInt(Integer::parseInt).toArray();if(f[0].equals("I")){System.out.println(GenotypeIndexCalculator.allelesToIndex(a));}else{System.out.println(GenotypeIndexCalculator.genotypeCount(p,n)+":"+Arrays.toString(GenotypeIndexCalculator.newToOldGenotypeMap(p,a)));}}}}''')
run(['java','-XX:-UsePerfData','-m','jdk.compiler/com.sun.tools.javac.Main','-proc:none','-cp',J,java])
rs=O/'probe.rs';rs.write_text(''.join('#[allow(dead_code)]\n#[path='+json.dumps(str(R/'src'/f'{n}.rs'))+'] mod '+n+';\n' for n in ['number_g','poly_number_g'])+r'''use std::io::{self,BufRead};fn main(){for l in io::stdin().lock().lines(){let l=l.unwrap();let f:Vec<_>=l.split_whitespace().collect();let p:usize=f[1].parse().unwrap();let n:usize=f[2].parse().unwrap();let a:Vec<usize>=f[3].split(',').map(|x|x.parse().unwrap()).collect();if f[0]=="I"{println!("{}",poly_number_g::index(&a,n).unwrap());}else{let count=poly_number_g::cardinality(p,n).unwrap();let v:Vec<u32>=(0..count as u32).collect();println!("{}:{:?}",count,poly_number_g::project(p,Some(&v),n,&a).unwrap().unwrap());}}}''')
env=dict(os.environ,CARGO_HOME=str(R/'.cargo'),RUSTUP_HOME=str(R/'.rustup'));run([R/'.cargo/bin/rustc','--edition=2024',rs,'-o',O/'probe'],env=env)
cases=[];groups={}
for p in [2,4,6]:
 start=len(cases)
 for n in range(1,6):
  for m in range(1,5):
   if n==1 and m>1:continue
   for tail in itertools.product(range(1,n),repeat=m-1):cases.append(f'M {p} {n} '+','.join(map(str,[0,*tail])))
  for gt in itertools.combinations_with_replacement(range(n),p):
   cases.append(f'I {p} {n} '+','.join(map(str,gt)));cases.append(f'I {p} {n} '+','.join(map(str,reversed(gt))))
 groups[str(p)]=len(cases)-start
text='\n'.join(cases)+'\n';original=run(['java','-XX:-UsePerfData','-cp',str(J)+os.pathsep+str(O),'PolyProbe'],input=text);rust=run([O/'probe'],input=text)
assert original==rust
report={'cases':len(cases),'by_ploidy':groups,'jar_sha256':sha,'input_sha256':hashlib.sha256(text.encode()).hexdigest(),'identical_output_sha256':hashlib.sha256(rust.encode()).hexdigest(),'apis':['genotypeCount','allelesToIndex','newToOldGenotypeMap'],'scope':'Pure nominal allele indices and sequential integer PL arrays, no CLI admission or biological input.'}
(O/'results.json').write_text(json.dumps(report,indent=2)+'\n');print(json.dumps(report))
