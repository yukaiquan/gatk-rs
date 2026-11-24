#!/usr/bin/env python3
"""Independent pinned four/five-sample AF, QD, ExcessHet and QUAL diagnostics."""
import argparse,hashlib,itertools,json,os,pathlib,random,subprocess
R=pathlib.Path(__file__).resolve().parents[1];p=argparse.ArgumentParser();p.add_argument('--out',type=pathlib.Path,required=True);a=p.parse_args();O=a.out.resolve();O.mkdir(parents=True,exist_ok=False)
J=R/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar';PIN='882e180707e0e6887885853fc486fa54098620fe9a80bdcdaaa655c7e3861365';assert hashlib.sha256(J.read_bytes()).hexdigest()==PIN

def ok(cmd,stdin=None,env=None):
 r=subprocess.run(list(map(str,cmd)),input=stdin,text=True,capture_output=True,timeout=120,env=env);assert r.returncode==0,(cmd,r.stderr[-3000:]);return r.stdout
j=O/'ThreeProbe.java';j.write_text('''import java.util.*;import htsjdk.variant.variantcontext.*;import org.broadinstitute.hellbender.tools.walkers.genotyper.*;import org.broadinstitute.hellbender.tools.walkers.genotyper.afcalc.*;import org.broadinstitute.hellbender.tools.walkers.annotator.*;
class ThreeProbe {public static void main(String[] args) throws Exception{Locale.setDefault(Locale.US);Scanner in=new Scanner(System.in);Allele r=Allele.create("T",true),a=Allele.create("A",false);var als=List.of(r,a,Allele.NON_REF_ALLELE);var calc=AlleleFrequencyCalculator.makeCalculator(new GenotypeCalculationArgumentCollection());while(in.hasNext()){String mode=in.next();int n=in.nextInt();var gs=new ArrayList<Genotype>();if(mode.equals("F")){var method=htsjdk.variant.vcf.VCFEncoder.class.getDeclaredMethod("formatQualValue",double.class);method.setAccessible(true);System.out.println(method.invoke(null,in.nextDouble()));}else if(mode.equals("A")){for(int k=0;k<n;k++){int[] pl=new int[6];for(int i=0;i<6;i++)pl[i]=in.nextInt();gs.add(new GenotypeBuilder("S"+k,List.of(r,a)).PL(pl).DP(24).make());}var vc=new VariantContextBuilder("x","c",1,1,als).genotypes(gs).make();var q=calc.calculate(vc);System.out.printf("%.9f %.9f %d%n",-10*q.log10ProbOnlyRefAlleleExists(),-10*q.getLog10PosteriorOfAlleleAbsent(a),q.getAlleleCountAtMLE(a));}else if(mode.equals("E")){for(int k=0;k<n;k++){int[] pl={in.nextInt(),in.nextInt(),in.nextInt()};int best=0;for(int i=1;i<3;i++)if(pl[i]<pl[best])best=i;gs.add(new GenotypeBuilder("S"+k,best==0?List.of(r,r):best==1?List.of(r,a):List.of(a,a)).PL(pl).make());}var vc=new VariantContextBuilder("x","c",1,1,List.of(r,a)).genotypes(gs).make();System.out.println(new ExcessHet().annotate(null,vc,null).get("ExcessHet"));}else if(mode.equals("Q")){double q=in.nextDouble();for(int k=0;k<n;k++){String gt=in.next();int x=in.nextInt(),y=in.nextInt();gs.add(new GenotypeBuilder("S"+k,gt.equals("0/0")?List.of(r,r):gt.equals("1/1")?List.of(a,a):List.of(r,a)).AD(new int[]{x,y}).DP(x+y).make());}var vc=new VariantContextBuilder("x","c",1,1,List.of(r,a)).genotypes(gs).log10PError(-q/10).make();System.out.println(QualByDepth.getDepth(vc.getGenotypes(),null)+" "+new QualByDepth().annotate(null,vc,null).get("QD"));}else{int[] pl=new int[6],ad=new int[3];for(int i=0;i<6;i++)pl[i]=in.nextInt();for(int i=0;i<3;i++)ad[i]=in.nextInt();var g=new GenotypeBuilder("S",List.of(r,a)).PL(pl).AD(ad).DP(Arrays.stream(ad).sum()).GQ(99).make();var v=AlleleSubsettingUtils.subsetAlleles(GenotypesContext.create(g),2,als,List.of(r,a),null,GenotypeAssignmentMethod.USE_PLS_TO_ASSIGN).get(0);System.out.println(List.of(r,a).indexOf(v.getAllele(0))+"/"+List.of(r,a).indexOf(v.getAllele(1))+" "+Math.min(99,v.getGQ())+" "+Arrays.toString(v.getPL()).replace(" ","")+" "+Arrays.toString(v.getAD()).replace(" ",""));}}}}
''')
rs=O/'probe.rs';rs.write_text(''.join('#[allow(dead_code)]\n#[path='+json.dumps(str(R/path))+'] mod '+mod+';\n' for path,mod in [('joint-oracle/site-qual/model.rs','af'),('native-gvcf-oracle/depth_annotations.rs','depth'),('src/bounded_annotations.rs','info'),('examples/joint_genotype_projection_dev.rs','projection')])+'''use std::io::{self,BufRead};fn main(){for l in io::stdin().lock().lines(){let l=l.unwrap();let mut v:Vec<_>=l.split_whitespace().collect();let n:usize=v.remove(1).parse().unwrap();match v[0]{"F"=>println!("{}",depth::cohort_qual(v[1].parse().unwrap()).unwrap()),"A"=>{let s:Vec<_>=(0..n).map(|k|af::Evidence::Present{depth:24,pl:std::array::from_fn(|i|v[1+6*k+i].parse().unwrap())}).collect();let q=af::calculate_cohort(&s).unwrap();println!("{:.9} {:.9} {}",q.qual,q.snp_qual,q.mle_snp_count);},"E"=>{let s:Vec<_>=(0..n).map(|k|std::array::from_fn(|i|v[1+3*k+i].parse().unwrap())).collect();println!("{}",info::excess_het_cohort(&s).unwrap());},"Q"=>{let q:f64=v[1].parse().unwrap();let s:Vec<_>=(0..n).map(|k|depth::Sample{gt:v[2+3*k],ad:[v[3+3*k].parse().unwrap(),v[4+3*k].parse().unwrap()]}).collect();let raw=depth::raw_qd_cohort(q,&s).unwrap();println!("{:.0} {}",q/raw,depth::qd_cohort(q,&s).unwrap());},_=>{let pl=v[1..7].join(",");let ad=v[7..10].join(",");let dp:u32=v[7..10].iter().map(|s|s.parse::<u32>().unwrap()).sum();let args=vec![dp.to_string(),"80".into(),".".into(),pl,ad];let t=projection::project_fields_capped(&args).unwrap();let f:Vec<_>=t.split('\\t').collect();println!("{} {} [{}] [{}]",f[0],f[2],f[3],f[4]);}}}}
''')
ok(['java','-XX:-UsePerfData','-m','jdk.compiler/com.sun.tools.javac.Main','-proc:none','-cp',J,j]);env=dict(os.environ,CARGO_HOME=str(R/'.cargo'),RUSTUP_HOME=str(R/'.rustup'));ok([R/'.cargo/bin/rustc','--edition=2024',rs,'-o',O/'probe'],env=env)
commands=[];counts={};rng=random.Random(20261127)
for n in [4,5]:
 base=[]
 for name in (['four_single','four_dual'] if n==4 else ['five_single','five_dual']):
  f=next(l.split('\t') for l in (R/'tests/work/cohort-native'/name/'original.g.vcf').read_text().splitlines() if not l.startswith('#') and l.split('\t')[4]!='<NON_REF>');keys=f[8].split(':');base.append([list(map(int,dict(zip(keys,s.split(':')))['PL'].split(','))) for s in f[9:]])
 for _ in range(40):
  sample=[]
  for k in range(n):
   pl=[rng.randrange(121) for _ in range(6)];m=min(pl);sample.append([x-m for x in pl])
  base.append(sample)
 for x in base:
  for order in [list(range(n)),list(range(n))[::-1],list(range(1,n))+[0]]:commands.append('A '+str(n)+' '+' '.join(map(str,sum([x[i] for i in order],[]))))
 triples=[[0,80,160],[80,0,80],[160,80,0],[0,0,0],[3,0,3],[4,0,4]]
 for _ in range(150):commands.append('E '+str(n)+' '+' '.join(map(str,sum([rng.choice(triples) for k in range(n)],[]))))
 options=[('0/0',24,0),('0/1',9,1),('0/1',8,2),('1/1',0,10)]
 for _ in range(100):
  samples=[rng.choice(options) for k in range(n)]
  if all(s[0]=='0/0' for s in samples):samples[0]=options[1]
  commands.append('Q '+str(n)+' 100 '+' '.join(str(v) for s in samples for v in s))
for v in [30,30.0049,30.005,30.0051,568.9949,568.995,568.9951,569,569.0049,569.005,569.995,100000]+[(i+0.005) for i in range(30,1030)]:commands.append('F 4 '+str(v))
stdin='\n'.join(commands)+'\n';gold=ok(['java','-XX:-UsePerfData','-cp',str(O)+':'+str(J),'ThreeProbe'],stdin).splitlines();got=ok([O/'probe'],stdin,{'PATH':''}).splitlines();assert len(gold)==len(got)==len(commands)
for i,(g,r) in enumerate(zip(gold,got)):assert g==r,(i,commands[i],g,r)
for cmd in commands:counts[cmd[0]]=counts.get(cmd[0],0)+1
trace='\n'.join(c+'\t'+g+'\t'+r for c,g,r in zip(commands,gold,got))+'\n';(O/'trace.tsv').write_text(trace)
(O/'verification.json').write_text(json.dumps(dict(jar_sha256=PIN,counts=counts,comparison='AF Phred equal at 9 decimals, MLE/ExcessHet/QD denominator/QUAL text exact',trace_sha256=hashlib.sha256(trace.encode()).hexdigest(),scope='bounded four/five sample components, not native homozygous-ALT admission'),indent=2)+'\n');print('PASS',counts)
