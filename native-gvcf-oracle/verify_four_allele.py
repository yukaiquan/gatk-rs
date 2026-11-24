#!/usr/bin/env python3
"""Independent pinned AF/subsetting API oracle. No native admission changes."""
import argparse,pathlib,subprocess,os,json,random,hashlib
R=pathlib.Path(__file__).resolve().parents[1];p=argparse.ArgumentParser();p.add_argument('--out',required=True,type=pathlib.Path);a=p.parse_args();O=a.out.resolve();O.mkdir(parents=True,exist_ok=False)
J=R/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar';PIN='882e180707e0e6887885853fc486fa54098620fe9a80bdcdaaa655c7e3861365';assert hashlib.sha256(J.read_bytes()).hexdigest()==PIN
def ok(cmd,stdin=None,env=None):
 r=subprocess.run(list(map(str,cmd)),input=stdin,text=True,capture_output=True,env=env,timeout=120);assert r.returncode==0,(cmd,r.stderr[-4000:]);return r.stdout
java=O/'CoreProbe.java';java.write_text('''import java.util.*;import htsjdk.variant.variantcontext.*;import org.broadinstitute.hellbender.tools.walkers.genotyper.*;import org.broadinstitute.hellbender.tools.walkers.genotyper.afcalc.*;
class CoreProbe{static String csv(int[] a){return String.join(",",Arrays.stream(a).mapToObj(Integer::toString).toList());}public static void main(String[] args){Locale.setDefault(Locale.ROOT);Scanner s=new Scanner(System.in);var als=List.of(Allele.create("T",true),Allele.create("A",false),Allele.create("C",false),Allele.NON_REF_ALLELE);var calc=AlleleFrequencyCalculator.makeCalculator(new GenotypeCalculationArgumentCollection());while(s.hasNext()){String mode=s.next();if(mode.equals("A")){var gs=new ArrayList<Genotype>();for(int k=0;k<2;k++){int[] pl=new int[10];for(int i=0;i<10;i++)pl[i]=s.nextInt();gs.add(new GenotypeBuilder("S"+k,List.of(als.get(0),als.get(1))).DP(24).PL(pl).make());}var vc=new VariantContextBuilder("x","c",1,1,als).genotypes(gs).make();var r=calc.calculate(vc);System.out.printf("%.9f %.9f %.9f %d %d%n",-10*r.log10ProbOnlyRefAlleleExists(),-10*r.getLog10PosteriorOfAlleleAbsent(als.get(1)),-10*r.getLog10PosteriorOfAlleleAbsent(als.get(2)),r.getAlleleCountAtMLE(als.get(1)),r.getAlleleCountAtMLE(als.get(2)));}else{String order=s.next();var keep=new ArrayList<Allele>();for(char c:order.toCharArray())keep.add(als.get(c-'0'));int[] pl=new int[10],ad=new int[4];for(int i=0;i<10;i++)pl[i]=s.nextInt();for(int i=0;i<4;i++)ad[i]=s.nextInt();var g=new GenotypeBuilder("S",List.of(als.get(0),als.get(1))).DP(Arrays.stream(ad).sum()).GQ(50).PL(pl).AD(ad).make();var out=AlleleSubsettingUtils.subsetAlleles(GenotypesContext.create(g),2,als,keep,null,GenotypeAssignmentMethod.USE_PLS_TO_ASSIGN).get(0);System.out.println(keep.indexOf(out.getAllele(0))+"/"+keep.indexOf(out.getAllele(1))+" "+out.getGQ()+" "+csv(out.getPL())+" "+csv(out.getAD()));}}}}
''')
rs=O/'probe.rs';rs.write_text('#[path='+json.dumps(str(R/'native-gvcf-oracle/four_allele.rs'))+'] mod af;\n#[path='+json.dumps(str(R/'native-gvcf-oracle/three_allele_projection.rs'))+'] mod proj;\n'+'''use std::io::{self,BufRead};fn csv(x:&[u32])->String{x.iter().map(u32::to_string).collect::<Vec<_>>().join(",")}fn main(){for l in io::stdin().lock().lines(){let l=l.unwrap();let v:Vec<_>=l.split_whitespace().collect();if v[0]=="A"{let samples=std::array::from_fn(|k|af::Evidence::Present{depth:24,pl:std::array::from_fn(|i|v[1+k*10+i].parse().unwrap())});match af::calculate(&samples){Ok(r)=>println!("{:.9} {:.9} {:.9} {} {}",r.qual,r.allele_qual[0],r.allele_qual[1],r.mle_snp_counts[0],r.mle_snp_counts[1]),Err(_)=>println!("REJECT")}}else{let keep:Vec<_>=v[1].bytes().map(|x|(x-b'0')as usize).collect();let pl=std::array::from_fn(|i|v[2+i].parse().unwrap());let ad=std::array::from_fn(|i|v[12+i].parse().unwrap());match proj::project(pl,ad,&keep){Ok(r)=>println!("{}/{} {} {} {}",r.gt[0],r.gt[1],r.gq,csv(&r.pl),csv(&r.ad)),Err(_)=>println!("REJECT")}}}}
''')
ok(['java','-XX:-UsePerfData','-m','jdk.compiler/com.sun.tools.javac.Main','-proc:none','-cp',J,java]);env=dict(os.environ,CARGO_HOME=str(R/'.cargo'),RUSTUP_HOME=str(R/'.rustup'));ok([R/'.cargo/bin/rustc','--edition=2024',rs,'-o',O/'probe'],env=env)
pairs=[(a,b) for b in range(4) for a in range(b+1)]
def perm(pl):
 m=[0,2,1,3];return [pl[max(m[a],m[b])*(max(m[a],m[b])+1)//2+min(m[a],m[b])] for a,b in pairs]
native=[]
for name in ['distinct_alt','swapped_alt']:
 line=next(l for l in (R/'tests/work/distinct-alt'/name/'original.g.vcf').read_text().splitlines() if not l.startswith('#') and l.split('\t')[4]!='<NON_REF>');f=line.split('\t');keys=f[8].split(':');native.append([list(map(int,dict(zip(keys,x.split(':')))['PL'].split(','))) for x in f[9:]])
matrix=list(native);labels=['native-distinct','native-swapped']
for n in range(1,13):matrix.append([[80,0,80,90,100,120,100,110,130,150],[n,0,80,90,100,120,100,110,130,150]]);labels.append('mle-'+str(n))
rng=random.Random(20261124)
for i in range(100):
 pair=[]
 for _ in range(2):
  pl=[rng.randrange(121) for _ in range(10)];m=min(pl);pair.append([x-m for x in pl])
 matrix.append(pair);labels.append('random-'+str(i))
base=len(matrix);matrix += [[perm(pl) for pl in pair] for pair in matrix];labels += [x+'-permuted' for x in labels]
commands=['A '+' '.join(map(str,pair[0]+pair[1])) for pair in matrix]
projection=[]
for pl in [p for pair in native for p in pair]+[p for pair in matrix[14:34] for p in pair]:
 for keep in ['012','021','01','02']:
  idx=[max(int(keep[a]),int(keep[b]))*(max(int(keep[a]),int(keep[b]))+1)//2+min(int(keep[a]),int(keep[b])) for b in range(len(keep)) for a in range(b+1)];vals=[pl[i] for i in idx]
  if vals.count(min(vals))!=1:continue
  command='P '+keep+' '+' '.join(map(str,pl+[12,7,5,0]));projection.append(command)
commands+=projection
stdin='\n'.join(commands)+'\n';gold=ok(['java','-XX:-UsePerfData','-cp',str(O)+':'+str(J),'CoreProbe'],stdin).splitlines();got=ok([O/'probe'],stdin,{'PATH':''}).splitlines();assert len(gold)==len(got)==len(commands)
max_error=0;counter=[]
for i,(g,r) in enumerate(zip(gold,got)):
 if i<len(matrix):
  a,b=g.split(),r.split();assert a[3:]==b[3:],(labels[i],g,r)
  error=max(abs(float(x)-float(y)) for x,y in zip(a[:3],b[:3]));max_error=max(max_error,error);assert a[:3]==b[:3],(labels[i],g,r,error)
  hard=[0,0]
  for pl in matrix[i]:
   a1,b1=pairs[pl.index(min(pl))]
   for allele in [a1,b1]:
    if allele in [1,2]:hard[allele-1]+=1
  if hard!=list(map(int,a[3:])):counter.append(dict(case=labels[i],hard=hard,mle=list(map(int,a[3:]))))
 else:assert g==r,(commands[i],g,r)
assert counter
for i in range(base):
 a=got[i].split();b=got[i+base].split();assert a[3:]==b[3:][::-1];assert a[:3]==[b[0],b[2],b[1]]
negative=['A '+' '.join(map(str,[1]*20)), 'P 013 '+' '.join(map(str,native[0][0]+[12,7,5,0])), 'P 012 '+' '.join(map(str,[0]*10+[12,7,5,0])), 'P 012 '+' '.join(map(str,native[0][0]+[12,7,5,1]))]
assert ok([O/'probe'],'\n'.join(negative)+'\n',{'PATH':''}).splitlines()==['REJECT']*len(negative)
trace='\n'.join(c+'\t'+g+'\t'+r for c,g,r in zip(commands,gold,got))+'\n';(O/'trace.tsv').write_text(trace)
(O/'verification.json').write_text(json.dumps(dict(jar_sha256=PIN,af_cases=len(matrix),negative_component_cases=len(negative),projection_cases=len(projection),max_phred_error=max_error,numerical_comparison='AF Phred equal at 9 decimals; MLE and all projection fields exact',counterexamples=counter[:20],trace_sha256=hashlib.sha256(trace.encode()).hexdigest(),scope='isolated components; supplied retention only'),indent=2)+'\n');print(len(matrix),'AF cases;',len(projection),'exact projection cases;',max_error,'max Phred error')
