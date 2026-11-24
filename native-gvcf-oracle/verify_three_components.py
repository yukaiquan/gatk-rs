#!/usr/bin/env python3
"""Independent pinned three-sample AF, QD, ExcessHet and retained-GT projection diagnostics."""
import argparse,hashlib,itertools,json,os,pathlib,random,subprocess
R=pathlib.Path(__file__).resolve().parents[1];p=argparse.ArgumentParser();p.add_argument('--out',type=pathlib.Path,required=True);a=p.parse_args();O=a.out.resolve();O.mkdir(parents=True,exist_ok=False)
J=R/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar';PIN='882e180707e0e6887885853fc486fa54098620fe9a80bdcdaaa655c7e3861365';assert hashlib.sha256(J.read_bytes()).hexdigest()==PIN

def ok(cmd,stdin=None,env=None):
 r=subprocess.run(list(map(str,cmd)),input=stdin,text=True,capture_output=True,timeout=120,env=env);assert r.returncode==0,(cmd,r.stderr[-3000:]);return r.stdout
j=O/'ThreeProbe.java';j.write_text('''import java.util.*;import htsjdk.variant.variantcontext.*;import org.broadinstitute.hellbender.tools.walkers.genotyper.*;import org.broadinstitute.hellbender.tools.walkers.genotyper.afcalc.*;import org.broadinstitute.hellbender.tools.walkers.annotator.*;
class ThreeProbe {public static void main(String[] args){Locale.setDefault(Locale.US);Scanner in=new Scanner(System.in);Allele r=Allele.create("T",true),a=Allele.create("A",false);var als=List.of(r,a,Allele.NON_REF_ALLELE);var calc=AlleleFrequencyCalculator.makeCalculator(new GenotypeCalculationArgumentCollection());while(in.hasNext()){String mode=in.next();var gs=new ArrayList<Genotype>();if(mode.equals("A")){for(int k=0;k<3;k++){int[] pl=new int[6];for(int i=0;i<6;i++)pl[i]=in.nextInt();gs.add(new GenotypeBuilder("S"+k,List.of(r,a)).PL(pl).DP(24).make());}var vc=new VariantContextBuilder("x","c",1,1,als).genotypes(gs).make();var q=calc.calculate(vc);System.out.printf("%.9f %.9f %d%n",-10*q.log10ProbOnlyRefAlleleExists(),-10*q.getLog10PosteriorOfAlleleAbsent(a),q.getAlleleCountAtMLE(a));}else if(mode.equals("E")){for(int k=0;k<3;k++){int[] pl={in.nextInt(),in.nextInt(),in.nextInt()};int best=0;for(int i=1;i<3;i++)if(pl[i]<pl[best])best=i;gs.add(new GenotypeBuilder("S"+k,best==0?List.of(r,r):best==1?List.of(r,a):List.of(a,a)).PL(pl).make());}var vc=new VariantContextBuilder("x","c",1,1,List.of(r,a)).genotypes(gs).make();System.out.println(new ExcessHet().annotate(null,vc,null).get("ExcessHet"));}else if(mode.equals("Q")){double q=in.nextDouble();for(int k=0;k<3;k++){String gt=in.next();int x=in.nextInt(),y=in.nextInt();gs.add(new GenotypeBuilder("S"+k,gt.equals("0/0")?List.of(r,r):gt.equals("1/1")?List.of(a,a):List.of(r,a)).AD(new int[]{x,y}).DP(x+y).make());}var vc=new VariantContextBuilder("x","c",1,1,List.of(r,a)).genotypes(gs).log10PError(-q/10).make();System.out.println(QualByDepth.getDepth(vc.getGenotypes(),null)+" "+new QualByDepth().annotate(null,vc,null).get("QD"));}else{int[] pl=new int[6],ad=new int[3];for(int i=0;i<6;i++)pl[i]=in.nextInt();for(int i=0;i<3;i++)ad[i]=in.nextInt();var g=new GenotypeBuilder("S",List.of(r,a)).PL(pl).AD(ad).DP(Arrays.stream(ad).sum()).GQ(99).make();var v=AlleleSubsettingUtils.subsetAlleles(GenotypesContext.create(g),2,als,List.of(r,a),null,GenotypeAssignmentMethod.USE_PLS_TO_ASSIGN).get(0);System.out.println(List.of(r,a).indexOf(v.getAllele(0))+"/"+List.of(r,a).indexOf(v.getAllele(1))+" "+Math.min(99,v.getGQ())+" "+Arrays.toString(v.getPL()).replace(" ","")+" "+Arrays.toString(v.getAD()).replace(" ",""));}}}}
''')
rs=O/'probe.rs';rs.write_text(''.join('#[allow(dead_code)]\n#[path='+json.dumps(str(R/path))+'] mod '+mod+';\n' for path,mod in [('joint-oracle/site-qual/model.rs','af'),('native-gvcf-oracle/depth_annotations.rs','depth'),('src/bounded_annotations.rs','info'),('examples/joint_genotype_projection_dev.rs','projection')])+'''use std::io::{self,BufRead};fn main(){for l in io::stdin().lock().lines(){let l=l.unwrap();let v:Vec<_>=l.split_whitespace().collect();match v[0]{"A"=>{let s=std::array::from_fn(|k|af::Evidence::Present{depth:24,pl:std::array::from_fn(|i|v[1+6*k+i].parse().unwrap())});let q=af::calculate_three(&s).unwrap();println!("{:.9} {:.9} {}",q.qual,q.snp_qual,q.mle_snp_count);},"E"=>{let s=std::array::from_fn(|k|std::array::from_fn(|i|v[1+3*k+i].parse().unwrap()));println!("{}",info::excess_het_three(&s).unwrap());},"Q"=>{let q:f64=v[1].parse().unwrap();let s=std::array::from_fn(|k|depth::Sample{gt:v[2+3*k],ad:[v[3+3*k].parse().unwrap(),v[4+3*k].parse().unwrap()]});let raw=depth::raw_qd_three(q,&s).unwrap();println!("{:.0} {}",q/raw,depth::qd_three(q,&s).unwrap());},_=>{let pl=v[1..7].join(",");let ad=v[7..10].join(",");let dp:u32=v[7..10].iter().map(|s|s.parse::<u32>().unwrap()).sum();let args=vec![dp.to_string(),"80".into(),".".into(),pl,ad];let t=projection::project_fields_capped(&args).unwrap();let f:Vec<_>=t.split('\\t').collect();println!("{} {} [{}] [{}]",f[0],f[2],f[3],f[4]);}}}}
''')
ok(['java','-XX:-UsePerfData','-m','jdk.compiler/com.sun.tools.javac.Main','-proc:none','-cp',J,j]);env=dict(os.environ,CARGO_HOME=str(R/'.cargo'),RUSTUP_HOME=str(R/'.rustup'));ok([R/'.cargo/bin/rustc','--edition=2024',rs,'-o',O/'probe'],env=env)
base=[]
for name in ['single','same_alt']:
 line=next(l for l in (R/'tests/work/three-native'/name/'original.g.vcf').read_text().splitlines() if not l.startswith('#') and l.split('\t')[4]!='<NON_REF>');f=line.split('\t');keys=f[8].split(':');base.append([list(map(int,dict(zip(keys,s.split(':')))['PL'].split(','))) for s in f[9:]])
for n in range(1,13):base.append([[80,0,80,90,100,120],[n,0,80,90,100,120],[0,42,627,42,627,627]])
base.append([[0]*6,[80,0,80,90,100,120],[0,42,627,42,627,627]])
rng=random.Random(20261126)
for _ in range(40):
 triple=[]
 for k in range(3):
  pl=[rng.randrange(121) for _ in range(6)];m=min(pl);triple.append([x-m for x in pl])
 base.append(triple)
commands=[]
for x in base:
 for perm in itertools.permutations(range(3)):commands.append('A '+' '.join(map(str,sum([x[i] for i in perm],[]))))
naf=len(commands)
triples=[[0,80,160],[80,0,80],[160,80,0],[0,0,80],[0,0,0],[3,0,3],[4,0,4]]
for x in itertools.product(triples,repeat=3):commands.append('E '+' '.join(map(str,sum(x,[]))))
neh=len(commands)-naf
for x in itertools.product([('0/0',10,0),('0/1',9,1),('0/1',8,2),('1/1',0,10)],repeat=3):
 if all(s[0]=='0/0' for s in x):continue
 commands.append('Q 100 '+' '.join(str(v) for s in x for v in s))
nqd=len(commands)-naf-neh
for pl,ad in [([0,80,160,90,170,180],[24,0,0]),([80,0,80,90,100,120],[12,12,0]),([160,80,0,170,90,180],[0,24,0])]:commands.append('P '+' '.join(map(str,pl+ad)))
stdin='\n'.join(commands)+'\n';gold=ok(['java','-XX:-UsePerfData','-cp',str(O)+':'+str(J),'ThreeProbe'],stdin).splitlines();got=ok([O/'probe'],stdin,{'PATH':''}).splitlines();assert len(gold)==len(got)==len(commands)
for i,(g,r) in enumerate(zip(gold,got)):assert g==r,(i,commands[i],g,r)
for i in range(0,naf,6):assert len(set(got[i:i+6]))==1,(i,'sample ordering')
pairs=[(0,0),(0,1),(1,1),(0,2),(1,2),(2,2)];counter=[]
for i in range(naf):
 vals=list(map(int,commands[i].split()[1:]));hard=sum(pairs[v.index(min(v))].count(1) for v in [vals[j:j+6] for j in range(0,18,6)])
 mle=int(gold[i].split()[-1])
 if hard!=mle:counter.append(dict(input=commands[i],hard_alt_copies=hard,mle=mle))
assert counter
trace='\n'.join(c+'\t'+g+'\t'+r for c,g,r in zip(commands,gold,got))+'\n';(O/'trace.tsv').write_text(trace)
(O/'verification.json').write_text(json.dumps(dict(jar_sha256=PIN,af_cases=naf,mle_counterexamples=counter[:12],mle_counterexample_count=len(counter),excesshet_cases=neh,qd_cases=nqd,projection_cases=3,comparison='AF Phred equal at 9 decimals; all MLE/annotation/depth/projection output exact',trace_sha256=hashlib.sha256(trace.encode()).hexdigest(),scope='independent three-sample components; native input remains narrower'),indent=2)+'\n');print('PASS',naf,'AF',neh,'ExcessHet',nqd,'QD and 3 genotype projections')
