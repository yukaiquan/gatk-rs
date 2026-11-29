#!/usr/bin/env python3
"""Pure numerical ploidy API audit; no biological input files."""
import argparse,hashlib,itertools,json,os,pathlib,subprocess
R=pathlib.Path(__file__).resolve().parents[1]
p=argparse.ArgumentParser();p.add_argument('--out',required=True);O=pathlib.Path(p.parse_args().out).resolve();O.mkdir(parents=True,exist_ok=False)
J=R/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar';sha=hashlib.sha256(J.read_bytes()).hexdigest();assert sha=='882e180707e0e6887885853fc486fa54098620fe9a80bdcdaaa655c7e3861365'
def run(cmd,**kw):
 q=subprocess.run(list(map(str,cmd)),text=True,capture_output=True,**kw);assert q.returncode==0,q.stderr;return q.stdout
java=O/'NRProbe.java';java.write_text('''import java.io.*;import java.util.*;import htsjdk.variant.variantcontext.*;import org.broadinstitute.hellbender.tools.walkers.genotyper.*;
public class NRProbe{
static List<Allele> labels(String s){var a=new ArrayList<Allele>();for(String x:s.split(","))a.add(x.equals("0")?Allele.create("A",true):x.equals("9")?Allele.NON_REF_ALLELE:Allele.create(x.equals("1")?"C":"G",false));return a;}
public static void main(String[]args)throws Exception{var r=new BufferedReader(new InputStreamReader(System.in));String l;while((l=r.readLine())!=null){var f=l.split(" ");int p=Integer.parseInt(f[1]);var s=labels(f[2]);var t=labels(f[3]);int[]map;if(f[0].equals("M")){map=AlleleSubsettingUtils.getIndexesOfRelevantAllelesForGVCF(s,t,1,new GenotypeBuilder("nominal",Collections.nCopies(p,s.get(0))).make(),false);}else{map=t.stream().mapToInt(s::indexOf).toArray();}int[]idx=f[0].equals("M")?GenotypeIndexCalculator.newToOldGenotypeMap(p,map):AlleleSubsettingUtils.subsettedPLIndices(p,s,t);int[]pl=Arrays.stream(idx).map(x->7+13*x).toArray();System.out.println(Arrays.toString(map)+":"+Arrays.toString(pl));}}}''')
run(['java','-XX:-UsePerfData','-m','jdk.compiler/com.sun.tools.javac.Main','-proc:none','-cp',J,java])
rs=O/'probe.rs';rs.write_text(''.join('#[allow(dead_code)]\n#[path='+json.dumps(str(R/'src'/f'{n}.rs'))+'] mod '+n+';\n' for n in ['number_g','poly_number_g','poly_nonref'])+r'''use std::io::{self,BufRead};use poly_nonref::{Label,merge_map,subset_map,project};fn labels(s:&str)->Vec<Label>{s.split(',').map(|x|match x{"0"=>Label::Ref,"9"=>Label::NonRef,_=>Label::Alt(x.parse().unwrap())}).collect()}fn main(){for l in io::stdin().lock().lines(){let l=l.unwrap();let f:Vec<_>=l.split_whitespace().collect();let p=f[1].parse().unwrap();let s=labels(f[2]);let t=labels(f[3]);let m=f[0]=="M";let map=if m{merge_map(&s,&t)}else{subset_map(&s,&t)}.unwrap();let n=poly_number_g::cardinality(p,s.len()).unwrap();let pl:Vec<_>=(0..n).map(|x|7+13*x as u32).collect();println!("{:?}:{:?}",map,project(p,Some(&pl),&s,&t,m).unwrap().unwrap());}}''')
env=dict(os.environ,CARGO_HOME=str(R/'.cargo'),RUSTUP_HOME=str(R/'.rustup'));run([R/'.cargo/bin/rustc','--edition=2024',rs,'-o',O/'probe'],env=env)
cases=[];groups={}
for p in [2,4,6]:
 start=len(cases)
 for n in range(3):
  for tail in itertools.permutations([1,2],n):
   for pos in range(n+1):
    a=list(tail);a.insert(pos,9);source=[0]+a
    for k in range(3):
     for target_tail in itertools.permutations([1,2],k):
      for nr_pos in [None, *range(k+1)]:
       target=[0]+list(target_tail)
       if nr_pos is not None:target.insert(nr_pos+1,9)
       cases.append(f'M {p} '+','.join(map(str,source))+' '+','.join(map(str,target)))
       if all(x in source for x in target):cases.append(f'S {p} '+','.join(map(str,source))+' '+','.join(map(str,target)))
 groups[str(p)]=len(cases)-start
text='\n'.join(cases)+'\n';original=run(['java','-XX:-UsePerfData','-cp',str(J)+os.pathsep+str(O),'NRProbe'],input=text);rust=run([O/'probe'],input=text);assert original==rust
report={'cases':len(cases),'by_ploidy':groups,'jar_sha256':sha,'input_sha256':hashlib.sha256(text.encode()).hexdigest(),'identical_output_sha256':hashlib.sha256(rust.encode()).hexdigest(),'scope':'Nominal in-memory labels and positive integer PL. Merge fallback versus exact subset; no files, sequences, GT inference or symbolic-star admission.'}
(O/'results.json').write_text(json.dumps(report,indent=2)+'\n');print(json.dumps(report))
