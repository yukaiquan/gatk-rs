#!/usr/bin/env python3
"""Independent star-aware AF API comparison; randomized inputs are diagnostics, not native admission."""
import argparse,pathlib,subprocess,os,json,random,hashlib
R=pathlib.Path(__file__).resolve().parents[1];p=argparse.ArgumentParser();p.add_argument('--out',required=True,type=pathlib.Path);a=p.parse_args();O=a.out.resolve();O.mkdir(parents=True,exist_ok=False)
J=R/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar';PIN='882e180707e0e6887885853fc486fa54098620fe9a80bdcdaaa655c7e3861365';assert hashlib.sha256(J.read_bytes()).hexdigest()==PIN
def ok(cmd,stdin=None,env=None):
 r=subprocess.run(list(map(str,cmd)),input=stdin,text=True,capture_output=True,env=env,timeout=120);assert r.returncode==0,(cmd,r.stderr[-4000:]);return r.stdout
java=O/'CoreProbe.java';java.write_text('''import java.util.*;import htsjdk.variant.variantcontext.*;import org.broadinstitute.hellbender.tools.walkers.genotyper.*;import org.broadinstitute.hellbender.tools.walkers.genotyper.afcalc.*;
class CoreProbe{static String csv(int[] a){return String.join(",",Arrays.stream(a).mapToObj(Integer::toString).toList());}public static void main(String[] args){Locale.setDefault(Locale.ROOT);Scanner s=new Scanner(System.in);var als=List.of(Allele.create("T",true),Allele.create("A",false),Allele.SPAN_DEL,Allele.NON_REF_ALLELE);var calc=AlleleFrequencyCalculator.makeCalculator(new GenotypeCalculationArgumentCollection());while(s.hasNext()){String mode=s.next();if(mode.equals("A")){var gs=new ArrayList<Genotype>();for(int k=0;k<2;k++){int[] pl=new int[10];for(int i=0;i<10;i++)pl[i]=s.nextInt();gs.add(new GenotypeBuilder("S"+k,List.of(als.get(0),als.get(1))).DP(24).PL(pl).make());}var vc=new VariantContextBuilder("x","c",1,1,als).genotypes(gs).make();var r=calc.calculate(vc);System.out.printf("%.9f %.9f %.9f %d %d%n",-10*r.log10ProbOnlyRefAlleleExists(),-10*r.getLog10PosteriorOfAlleleAbsent(als.get(1)),-10*r.getLog10PosteriorOfAlleleAbsent(als.get(2)),r.getAlleleCountAtMLE(als.get(1)),r.getAlleleCountAtMLE(als.get(2)));}else{String order=s.next();var keep=new ArrayList<Allele>();for(char c:order.toCharArray())keep.add(als.get(c-'0'));int[] pl=new int[10],ad=new int[4];for(int i=0;i<10;i++)pl[i]=s.nextInt();for(int i=0;i<4;i++)ad[i]=s.nextInt();var g=new GenotypeBuilder("S",List.of(als.get(0),als.get(1))).DP(Arrays.stream(ad).sum()).GQ(50).PL(pl).AD(ad).make();var out=AlleleSubsettingUtils.subsetAlleles(GenotypesContext.create(g),2,als,keep,null,GenotypeAssignmentMethod.USE_PLS_TO_ASSIGN).get(0);System.out.println(keep.indexOf(out.getAllele(0))+"/"+keep.indexOf(out.getAllele(1))+" "+out.getGQ()+" "+csv(out.getPL())+" "+csv(out.getAD()));}}}}
''')
rs=O/'probe.rs';rs.write_text('#[path='+json.dumps(str(R/'native-gvcf-oracle/four_allele.rs'))+'] mod af;\n#[path='+json.dumps(str(R/'native-gvcf-oracle/three_allele_projection.rs'))+'] mod proj;\n'+'''use std::io::{self,BufRead};fn csv(x:&[u32])->String{x.iter().map(u32::to_string).collect::<Vec<_>>().join(",")}fn main(){for l in io::stdin().lock().lines(){let l=l.unwrap();let v:Vec<_>=l.split_whitespace().collect();if v[0]=="A"{let samples=std::array::from_fn(|k|af::Evidence::Present{depth:24,pl:std::array::from_fn(|i|v[1+k*10+i].parse().unwrap())});match af::calculate_star(&samples){Ok(r)=>println!("{:.9} {:.9} {:.9} {} {}",r.qual,r.allele_qual[0],r.allele_qual[1],r.mle_snp_counts[0],r.mle_snp_counts[1]),Err(_)=>println!("REJECT")}}else{let keep:Vec<_>=v[1].bytes().map(|x|(x-b'0')as usize).collect();let pl=std::array::from_fn(|i|v[2+i].parse().unwrap());let ad=std::array::from_fn(|i|v[12+i].parse().unwrap());match proj::project(pl,ad,&keep){Ok(r)=>println!("{}/{} {} {} {}",r.gt[0],r.gt[1],r.gq,csv(&r.pl),csv(&r.ad)),Err(_)=>println!("REJECT")}}}}
''')
ok(['java','-XX:-UsePerfData','-m','jdk.compiler/com.sun.tools.javac.Main','-proc:none','-cp',J,java]);env=dict(os.environ,CARGO_HOME=str(R/'.cargo'),RUSTUP_HOME=str(R/'.rustup'));ok([R/'.cargo/bin/rustc','--edition=2024',rs,'-o',O/'probe'],env=env)
matrix=[];labels=[];projection=[]
for name in ['deletion_A','deletion_B','deletion_A_strand']:
 line=next(l for l in (R/'tests/work/overlap-native'/name/'original.g.vcf').read_text().splitlines() if not l.startswith('#') and l.split('\t')[1]=='452');f=line.split('\t');keys=f[8].split(':');ps=[list(map(int,dict(zip(keys,x.split(':')))['PL'].split(','))) for x in f[9:]]
 matrix.append(ps);labels.append('native-'+name)
 for sample in f[9:]:
  d=dict(zip(keys,sample.split(':')));projection.append('P 012 '+' '.join(d['PL'].split(',')+d['AD'].split(',')))
# Strong star evidence with progressively stronger SNP evidence catches treating star as a SNP.
for n in [0,1,3,10,20,30,40,80,200]:
 matrix.append([[200,220,400,0,220,200,220,420,220,440],[n,0,80,90,100,120,100,110,130,150]]);labels.append('star-strong-snp-'+str(n))
rng=random.Random(20261125)
for i in range(100):
 pair=[]
 for _ in range(2):
  pl=[rng.randrange(121) for _ in range(10)];m=min(pl);pair.append([x-m for x in pl])
 matrix.append(pair);labels.append('diagnostic-'+str(i))
base=len(matrix);matrix += [pair[::-1] for pair in matrix];labels += [x+'-sample-swapped' for x in labels]
commands=['A '+' '.join(map(str,pair[0]+pair[1])) for pair in matrix]+projection
stdin='\n'.join(commands)+'\n';gold=ok(['java','-XX:-UsePerfData','-cp',str(O)+':'+str(J),'CoreProbe'],stdin).splitlines();got=ok([O/'probe'],stdin,{'PATH':''}).splitlines();assert len(gold)==len(got)==len(commands)
for i,(g,r) in enumerate(zip(gold,got)):assert g==r,(labels[i] if i<len(matrix) else 'projection',g,r)
for i in range(base):assert got[i]==got[i+base],(labels[i],'sample order')
assert float(got[3].split()[0])<30,got[3]
trace='\n'.join(c+'\t'+g+'\t'+r for c,g,r in zip(commands,gold,got))+'\n';(O/'trace.tsv').write_text(trace)
(O/'verification.json').write_text(json.dumps(dict(jar_sha256=PIN,af_cases=len(matrix),projection_cases=len(projection),comparison='Phred exact at nine decimals; MLE/GT/GQ/PL/AD exact',trace_sha256=hashlib.sha256(trace.encode()).hexdigest(),native_cases=labels[:3],star_counterexamples=[dict(case=labels[i],result=gold[i]) for i in range(3,12)],scope='component diagnostics do not broaden native entry'),indent=2)+'\n');print('PASS',len(matrix),'star AF;',len(projection),'star projections')
