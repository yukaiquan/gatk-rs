#!/usr/bin/env python3
"""Bounded in-memory AF API oracle, no genomic file inputs or outputs."""
import argparse,hashlib,json,os,pathlib,random,subprocess
R=pathlib.Path(__file__).resolve().parents[1];p=argparse.ArgumentParser();p.add_argument('--out',required=True);O=pathlib.Path(p.parse_args().out).resolve();O.mkdir(parents=True,exist_ok=False)
J=R/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar';sha=hashlib.sha256(J.read_bytes()).hexdigest();assert sha=='882e180707e0e6887885853fc486fa54098620fe9a80bdcdaaa655c7e3861365'
def run(cmd,**kw):
 q=subprocess.run(list(map(str,cmd)),text=True,capture_output=True,**kw);assert q.returncode==0,q.stderr;return q.stdout
java=O/'AFProbe.java';java.write_text('''import java.util.*;import java.io.*;import java.lang.reflect.*;import htsjdk.variant.variantcontext.*;import org.broadinstitute.hellbender.tools.walkers.genotyper.afcalc.*;
class AFProbe{public static void main(String[]args)throws Exception{Locale.setDefault(Locale.ROOT);Method calc=AlleleFrequencyCalculator.class.getDeclaredMethod("calculate",int.class,List.class,List.class,int.class,int.class);calc.setAccessible(true);Method eff=AlleleFrequencyCalculator.class.getDeclaredMethod("effectiveAlleleCounts",List.class,double[].class);eff.setAccessible(true);BufferedReader in=new BufferedReader(new InputStreamReader(System.in));String l;while((l=in.readLine())!=null){String[]f=l.split(" ");int p=Integer.parseInt(f[0]);var labels=List.of(Allele.create("A",true),Allele.create("C",false));var gs=new ArrayList<Genotype>();for(int i=1;i<f.length;i++){int[]pl=Arrays.stream(f[i].split(",")).mapToInt(Integer::parseInt).toArray();gs.add(new GenotypeBuilder("entry"+i,Collections.nCopies(p,labels.get(0))).PL(pl).make());}var c=new AlleleFrequencyCalculator(10.0,0.01,0.01,p);var r=(AFCalculationResult)calc.invoke(c,2,labels,gs,p,1);double[]first=(double[])eff.invoke(c,gs,new double[]{-Math.log10(2),-Math.log10(2)});System.out.printf("%.17g %.17g %.17g %d %.17g %.17g%n",-10*r.log10ProbOnlyRefAlleleExists(),r.log10ProbOnlyRefAlleleExists(),Math.pow(10,r.log10ProbVariantPresent()),r.getAlleleCountAtMLE(labels.get(1)),first[0],first[1]);}}}''')
run(['java','-XX:-UsePerfData','-m','jdk.compiler/com.sun.tools.javac.Main','-proc:none','-cp',J,java])
rs=O/'probe.rs';rs.write_text(''.join('#[allow(dead_code)]\n#[path='+json.dumps(str(R/'src'/f'{n}.rs'))+'] mod '+n+';\n' for n in ['number_g','poly_number_g','poly_af'])+r'''use std::io::{self,BufRead};fn main(){for l in io::stdin().lock().lines(){let l=l.unwrap();let f:Vec<_>=l.split_whitespace().collect();let p=f[0].parse().unwrap();let v:Vec<Vec<u32>>=f[1..].iter().map(|s|s.split(',').map(|x|x.parse().unwrap()).collect()).collect();let entries:Vec<&[u32]>=v.iter().map(Vec::as_slice).collect();let r=poly_af::calculate(p,&entries).unwrap();println!("{:.17} {:.17} {:.17} {} {:.17} {:.17}",r.qual,r.log10_only_ref,r.probability_nonref,r.mle_alt_count,r.initial_expected_copies[0],r.initial_expected_copies[1]);}}''')
env=dict(os.environ,CARGO_HOME=str(R/'.cargo'),RUSTUP_HOME=str(R/'.rustup'));run([R/'.cargo/bin/rustc','--edition=2024',rs,'-o',O/'probe'],env=env)
rng=random.Random(410062);cases=[];matrix=[]
def add(p,entries,label):cases.append(str(p)+' '+' '.join(','.join(map(str,v)) for v in entries));matrix.append((p,entries,label))
for p in [4,6]:
 for n in [1,2,3]:
  add(p,[[17]*(p+1) for _ in range(n)],'flat-positive')
  add(p,[[1000]*(p+1) for _ in range(n)],'upper-bound-flat')
  for dosage in range(p+1):
   edge=[1000]*(p+1);edge[dosage]=1;add(p,[edge]*n,'upper-bound-dosage')
  for dosage in range(p+1):
   a=[201]*(p+1);a[dosage]=1;b=[1]+[201]*p
   add(p,[a]+[b]*(n-1),'dosage-basis')
  for _ in range(60):add(p,[[rng.randrange(1,201) for _ in range(p+1)] for _ in range(n)],'random')
  # Identical direct PL winner across weak/strong evidence is not assumed to fix MLE.
  for gap in [1,2,3,4,5,8,15,30,80]:
   a=[gap+1,1]+[100]*(p-1);add(p,[a]+[[1]+[100]*p]*(n-1),'weak-evidence')
base=list(matrix)
for p,entries,label in base:
 if len(entries)>1:add(p,list(reversed(entries)),label+'-reversed')
text='\n'.join(cases)+'\n';gold=run(['java','-XX:-UsePerfData','-cp',str(J)+os.pathsep+str(O),'AFProbe'],input=text).splitlines();got=run([O/'probe'],input=text).splitlines();assert len(gold)==len(got)==len(cases)
maxerr=[0.0]*6;examples=[]
limits=[1e-9,1e-10,1e-12,0,1e-10,1e-10]
for i,(a,b) in enumerate(zip(gold,got)):
 a=list(map(float,a.split()));b=list(map(float,b.split()))
 for k,(x,y,tol) in enumerate(zip(a,b,limits)):
  error=abs(x-y);maxerr[k]=max(maxerr[k],error);assert error<=tol,(i,k,cases[i],a,b,error)
 p,entries,label=matrix[i];direct=sum(v.index(min(v)) for v in entries)
 if direct!=int(a[3]) and len(examples)<5:examples.append({'pl':entries,'ploidy':p,'direct_PL_winner_ALT_copies':direct,'original_rounded_AF_copies':int(a[3]),'qual':a[0]})
 assert abs(b[4]+b[5]-p*len(entries))<1e-10
assert examples,'need a case that separates direct calls from AF copies'
report={'cases':len(cases),'groups':{k:sum(x[2]==k for x in matrix) for k in sorted(set(x[2] for x in matrix))},'explicit_pseudocounts':[10.0,0.01],'columns':['QUAL','log10_only_ref','probability_nonref','rounded_ALT_copies','initial_REF_effective_copies','initial_ALT_effective_copies'],'absolute_error_limits':limits,'observed_max_absolute_errors':maxerr,'direct_call_counterexamples':examples,'jar_sha256':sha,'numeric_input_sha256':hashlib.sha256(text.encode()).hexdigest(),'original_output_sha256':hashlib.sha256(('\n'.join(gold)+'\n').encode()).hexdigest(),'rust_output_sha256':hashlib.sha256(('\n'.join(got)+'\n').encode()).hexdigest(),'scope':'Biallelic 4/6 ploidy, 1–3 in-memory entries with strictly positive PL; no genomic file, actual sample or CLI.'}
(O/'results.json').write_text(json.dumps(report,indent=2)+'\n');print(json.dumps(report))
