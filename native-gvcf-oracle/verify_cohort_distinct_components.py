#!/usr/bin/env python3
"""Independent pinned AF/subsetting API oracle. No native admission changes."""
import argparse,pathlib,subprocess,os,json,random,hashlib
R=pathlib.Path(__file__).resolve().parents[1];p=argparse.ArgumentParser();p.add_argument('--out',required=True,type=pathlib.Path);a=p.parse_args();O=a.out.resolve();O.mkdir(parents=True,exist_ok=False)
J=R/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar';PIN='882e180707e0e6887885853fc486fa54098620fe9a80bdcdaaa655c7e3861365';assert hashlib.sha256(J.read_bytes()).hexdigest()==PIN
def ok(cmd,stdin=None,env=None):
 r=subprocess.run(list(map(str,cmd)),input=stdin,text=True,capture_output=True,env=env,timeout=120);assert r.returncode==0,(cmd,r.stderr[-4000:]);return r.stdout
java=O/'CoreProbe.java';java.write_text('''import java.util.*;import htsjdk.variant.variantcontext.*;import org.broadinstitute.hellbender.tools.walkers.genotyper.*;import org.broadinstitute.hellbender.tools.walkers.genotyper.afcalc.*;
class CoreProbe{static String csv(int[] a){return String.join(",",Arrays.stream(a).mapToObj(Integer::toString).toList());}public static void main(String[] args){Locale.setDefault(Locale.ROOT);Scanner s=new Scanner(System.in);var als=List.of(Allele.create("T",true),Allele.create("A",false),Allele.create("C",false),Allele.NON_REF_ALLELE);var calc=AlleleFrequencyCalculator.makeCalculator(new GenotypeCalculationArgumentCollection());while(s.hasNext()){String mode=s.next();if(mode.equals("A")||mode.equals("R")){var gs=new ArrayList<Genotype>();int n=s.nextInt();for(int k=0;k<n;k++){int[] pl=new int[10];for(int i=0;i<10;i++)pl[i]=s.nextInt();gs.add(new GenotypeBuilder("S"+k,List.of(als.get(0),als.get(1))).DP(24).PL(mode.equals("R")?Arrays.copyOf(pl,6):pl).make());}var vc=new VariantContextBuilder("x","c",1,1,mode.equals("R")?als.subList(0,3):als).genotypes(gs).make();var r=calc.calculate(vc);System.out.printf("%.9f %.9f %.9f %d %d%n",-10*r.log10ProbOnlyRefAlleleExists(),-10*r.getLog10PosteriorOfAlleleAbsent(als.get(1)),-10*r.getLog10PosteriorOfAlleleAbsent(als.get(2)),r.getAlleleCountAtMLE(als.get(1)),r.getAlleleCountAtMLE(als.get(2)));}else{String order=s.next();var keep=new ArrayList<Allele>();for(char c:order.toCharArray())keep.add(als.get(c-'0'));int[] pl=new int[10],ad=new int[4];for(int i=0;i<10;i++)pl[i]=s.nextInt();for(int i=0;i<4;i++)ad[i]=s.nextInt();var g=new GenotypeBuilder("S",List.of(als.get(0),als.get(1))).DP(Arrays.stream(ad).sum()).GQ(50).PL(pl).AD(ad).make();var out=AlleleSubsettingUtils.subsetAlleles(GenotypesContext.create(g),2,als,keep,null,GenotypeAssignmentMethod.USE_PLS_TO_ASSIGN).get(0);System.out.println(keep.indexOf(out.getAllele(0))+"/"+keep.indexOf(out.getAllele(1))+" "+out.getGQ()+" "+csv(out.getPL())+" "+csv(out.getAD()));}}}}
''')
rs=O/'probe.rs';rs.write_text('#[path='+json.dumps(str(R/'native-gvcf-oracle/four_allele.rs'))+'] mod af;\n#[path='+json.dumps(str(R/'native-gvcf-oracle/three_allele_projection.rs'))+'] mod proj;\n'+'''use std::io::{self,BufRead};fn csv(x:&[u32])->String{x.iter().map(u32::to_string).collect::<Vec<_>>().join(",")}fn main(){for l in io::stdin().lock().lines(){let l=l.unwrap();let v:Vec<_>=l.split_whitespace().collect();if v[0]=="A"||v[0]=="R"{let n:usize=v[1].parse().unwrap();let samples:Vec<_>=(0..n).map(|k|af::Evidence::Present{depth:24,pl:std::array::from_fn(|i|v[2+k*10+i].parse().unwrap())}).collect();match if v[0]=="R" {af::calculate_cohort_real_alts(&samples)}else if n==2 {af::calculate(samples.as_slice().try_into().unwrap())}else{af::calculate_cohort(&samples)}{Ok(r)=>println!("{:.9} {:.9} {:.9} {} {}",r.qual,r.allele_qual[0],r.allele_qual[1],r.mle_snp_counts[0],r.mle_snp_counts[1]),Err(_)=>println!("REJECT")}}else{let keep:Vec<_>=v[1].bytes().map(|x|(x-b'0')as usize).collect();let pl=std::array::from_fn(|i|v[2+i].parse().unwrap());let ad=std::array::from_fn(|i|v[12+i].parse().unwrap());match proj::project(pl,ad,&keep){Ok(r)=>println!("{}/{} {} {} {}",r.gt[0],r.gt[1],r.gq,csv(&r.pl),csv(&r.ad)),Err(_)=>println!("REJECT")}}}}
''')
ok(['java','-XX:-UsePerfData','-m','jdk.compiler/com.sun.tools.javac.Main','-proc:none','-cp',J,java]);env=dict(os.environ,CARGO_HOME=str(R/'.cargo'),RUSTUP_HOME=str(R/'.rustup'));ok([R/'.cargo/bin/rustc','--edition=2024',rs,'-o',O/'probe'],env=env)
pairs=[(a,b) for b in range(4) for a in range(b+1)]
def perm(pl):
 m=[0,2,1,3];return [pl[max(m[a],m[b])*(max(m[a],m[b])+1)//2+min(m[a],m[b])] for a,b in pairs]
matrices=[];labels=[];reference_pairs=[]
for n,name in [(3,'three_distinct'),(4,'four_distinct'),(5,'five_distinct')]:
 d=R/'tests/work/cohort-distinct-native'/name;f=next(l.split('\t') for l in (d/'original.g.vcf').read_text().splitlines() if not l.startswith('#') and l.split('\t')[4]!='<NON_REF>');keys=f[8].split(':');vals=[dict(zip(keys,x.split(':'))) for x in f[9:]];pls=[list(map(int,v['PL'].split(','))) for v in vals];donors=[p for p,v in zip(pls,vals) if v['AD']!='.']
 reference_pairs.append((len(matrices),len(matrices)+1));matrices.extend([pls,donors]);labels.extend([name+'-all',name+'-omit-reference'])
 for strength in [1,3,10,30,60,120]:
  reference=[0,strength,2*strength,strength,2*strength,2*strength,strength,2*strength,2*strength,2*strength]
  for weak in range(1,81):
   a=[80,0,80,90,100,120,100,110,130,150];b=perm([weak,0,weak,90,100,120,100,110,130,150]);matrices.append([a,b]+[reference]*(n-2));labels.append(f'n{n}-reference{strength}-alt{weak}')
rng=random.Random(20261129)
for n in [3,4,5]:
 for j in range(40):
  xs=[]
  for _ in range(n):
   pl=[rng.randrange(121) for _ in range(10)];mi=min(pl);xs.append([v-mi for v in pl])
  matrices.append(xs);labels.append(f'random{n}-{j}')
base=len(matrices);matrices += [[perm(p) for p in xs] for xs in matrices];labels += [x+'-swapped' for x in labels]
commands=['A '+str(len(xs))+' '+' '.join(map(str,sum(xs,[]))) for xs in matrices]
projection=[]
for n in [3,4,5]:
 f=next(l.split('\t') for l in (R/'tests/work/cohort-distinct-native'/(['three','four','five'][n-3]+'_distinct')/'original.g.vcf').read_text().splitlines() if not l.startswith('#') and l.split('\t')[4]!='<NON_REF>');keys=f[8].split(':')
 for col in f[9:]:
  v=dict(zip(keys,col.split(':')));pl=list(map(int,v['PL'].split(',')));ad=[int(v['MIN_DP']),0,0,0] if v['AD']=='.' else list(map(int,v['AD'].split(',')))
  for keep in ['012','021']:projection.append('P '+keep+' '+' '.join(map(str,pl+ad)))
real_commands=['R '+str(len(xs))+' '+' '.join(map(str,sum(xs,[]))) for xs in matrices if len(xs)>=3]
commands+=real_commands+projection
stdin='\n'.join(commands)+'\n';gold=ok(['java','-XX:-UsePerfData','-cp',str(O)+':'+str(J),'CoreProbe'],stdin).splitlines();got=ok([O/'probe'],stdin,{'PATH':''}).splitlines();assert len(gold)==len(got)==len(commands)
for c,g,r in zip(commands,gold,got):assert g==r,(c,g,r)
reference_effect=[]
for i,j in reference_pairs:
 assert gold[i]!=gold[j],(labels[i],gold[i],gold[j]);reference_effect.append(dict(case=labels[i],all_samples=gold[i],without_reference=gold[j]))
# Same donors and count, changing only reference likelihoods must affect MLE in at least one counterexample.
mle_effect=[]
for i in range(base):
 if '-reference1-' not in labels[i]:continue
 other=labels.index(labels[i].replace('-reference1-','-reference120-'))
 if gold[i].split()[3:]!=gold[other].split()[3:]:mle_effect.append(dict(weak_ref=labels[i],weak_result=gold[i],strong_result=gold[other]))
assert mle_effect,'reference strength must change MLE witness'
for i in range(base):
 x=gold[i].split();y=gold[i+base].split();assert x==[y[0],y[2],y[1],y[4],y[3]]
real_labels=[label for label,xs in zip(labels,matrices) if len(xs)>=3]
real_results=dict(zip(real_labels,gold[len(matrices):len(matrices)+len(real_commands)]))
real_mle_effect=[]
for label,result in real_results.items():
 if '-reference1-' not in label or label.endswith('-swapped'):continue
 strong=real_results[label.replace('-reference1-','-reference120-')]
 if result.split()[3:]!=strong.split()[3:]:real_mle_effect.append(dict(case=label,weak_result=result,strong_result=strong))
assert real_mle_effect,'real-ALT runtime model must have reference MLE witnesses'
trace='\n'.join(c+'\t'+g+'\t'+r for c,g,r in zip(commands,gold,got))+'\n';(O/'trace.tsv').write_text(trace)
(O/'verification.json').write_text(json.dumps(dict(jar_sha256=PIN,af_cases=len(matrices),real_alt_af_cases=len(real_commands),projection_cases=len(projection),comparison='AF Phred equal at nine decimals; MLE and projection exact',reference_effect=reference_effect,mle_effect=mle_effect,real_mle_effect=real_mle_effect,trace_sha256=hashlib.sha256(trace.encode()).hexdigest(),scope='independent API components; diagnostics are not untouched producer evidence'),indent=2)+'\n');print('PASS',len(matrices),'four-allele AF',len(real_commands),'real-ALT AF',len(projection),'projection;',len(mle_effect),'four-allele and',len(real_mle_effect),'real-ALT reference MLE witnesses')
