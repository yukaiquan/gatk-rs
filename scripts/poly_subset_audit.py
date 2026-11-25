#!/usr/bin/env python3
"""In-memory original subsetting API: nominal labels and numeric arrays only."""
import argparse,hashlib,json,math,os,pathlib,random,subprocess
R=pathlib.Path(__file__).resolve().parents[1]
p=argparse.ArgumentParser();p.add_argument('--out',required=True);O=pathlib.Path(p.parse_args().out).resolve();O.mkdir(parents=True,exist_ok=False)
J=R/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar';sha=hashlib.sha256(J.read_bytes()).hexdigest();assert sha=='882e180707e0e6887885853fc486fa54098620fe9a80bdcdaaa655c7e3861365'
def run(cmd,**kw):
 q=subprocess.run(list(map(str,cmd)),text=True,capture_output=True,**kw);assert q.returncode==0,q.stderr;return q.stdout
java=O/'SubsetProbe.java';java.write_text('''import java.util.*;import java.io.*;import htsjdk.variant.variantcontext.*;import org.broadinstitute.hellbender.tools.walkers.genotyper.*;
class SubsetProbe{static int[] nums(String s){return Arrays.stream(s.split(",")).mapToInt(Integer::parseInt).toArray();}static String csv(int[] a){return a==null?"-":String.join(",",Arrays.stream(a).mapToObj(Integer::toString).toList());}public static void main(String[]args)throws Exception{BufferedReader in=new BufferedReader(new InputStreamReader(System.in));String l;while((l=in.readLine())!=null){String[]f=l.split(" ");int p=Integer.parseInt(f[0]),n=Integer.parseInt(f[1]);var als=new ArrayList<Allele>();als.add(Allele.create("A",true));for(int i=1;i<n;i++)als.add(Allele.create("<LABEL"+i+">",false));var keep=Arrays.stream(nums(f[2])).mapToObj(als::get).toList();var gt=Arrays.stream(nums(f[3])).mapToObj(i->i<0?Allele.NO_CALL:als.get(i)).toList();var b=new GenotypeBuilder("numeric",gt);if(!f[4].equals("-"))b.PL(nums(f[4]));if(!f[5].equals("-"))b.AD(nums(f[5]));if(!f[6].equals("-"))b.GQ(Integer.parseInt(f[6]));try{var g=AlleleSubsettingUtils.subsetAlleles(GenotypesContext.create(b.make()),p,als,keep,null,GenotypeAssignmentMethod.USE_PLS_TO_ASSIGN).get(0);System.out.println(String.join(",",g.getAlleles().stream().map(a->Integer.toString(keep.indexOf(a))).toList())+"|"+(g.hasGQ()?g.getGQ():"-")+"|"+csv(g.getPL())+"|"+csv(g.getAD()));}catch(Exception e){System.out.println("ERROR:"+e.getClass().getSimpleName());}}}}
''')
run(['java','-XX:-UsePerfData','-m','jdk.compiler/com.sun.tools.javac.Main','-proc:none','-cp',J,java])
rs=O/'probe.rs';rs.write_text(''.join('#[allow(dead_code)]\n#[path='+json.dumps(str(R/'src'/f'{n}.rs'))+'] mod '+n+';\n' for n in ['number_g','poly_number_g','poly_subset'])+r'''
use std::io::{self,BufRead};fn vec(s:&str)->Option<Vec<u32>>{if s=="-"{None}else{Some(s.split(',').map(|v|v.parse().unwrap()).collect())}}fn csv(v:Option<Vec<u32>>)->String{v.map(|v|v.iter().map(u32::to_string).collect::<Vec<_>>().join(",")).unwrap_or("-".into())}fn main(){for l in io::stdin().lock().lines(){let l=l.unwrap();let f:Vec<_>=l.split_whitespace().collect();let n=f[1].parse().unwrap();let keep:Vec<usize>=f[2].split(',').map(|v|v.parse().unwrap()).collect();let gt:Vec<Option<usize>>=f[3].split(',').map(|v|if v=="-1"{None}else{Some(v.parse().unwrap())}).collect();let pl=vec(f[4]);let ad=vec(f[5]);let gq=if f[6]=="-"{None}else{Some(f[6].parse().unwrap())};match poly_subset::subset(n,&keep,poly_subset::Evidence{original_gt:&gt,pl:pl.as_deref(),ad:ad.as_deref(),gq}){Ok(r)=>println!("{}|{}|{}|{}",r.gt.iter().map(|v|v.map(|x|x.to_string()).unwrap_or("-1".into())).collect::<Vec<_>>().join(","),r.gq.map(|v|v.to_string()).unwrap_or("-".into()),csv(r.pl),csv(r.ad)),Err(_)=>println!("REJECT")}}}
''')
env=dict(os.environ,CARGO_HOME=str(R/'.cargo'),RUSTUP_HOME=str(R/'.rustup'));run([R/'.cargo/bin/rustc','--edition=2024',rs,'-o',O/'probe'],env=env)
rng=random.Random(20261125);cases=[];labels=[]
def add(p,n,keep,gt,pl,ad,gq,label):
 def field(v):return '-' if v is None else ','.join(map(str,v))
 cases.append(f'{p} {n} '+field(keep)+' '+field(gt)+' '+field(pl)+' '+field(ad)+' '+('-' if gq is None else str(gq)));labels.append(label)
for p in [4,6]:
 for n in [2,3,4]:
  count=math.comb(n+p-1,p)
  maps=[[0],[0,1],list(range(n)),[0,*range(n-1,0,-1)]]
  if n>2:maps.append([0,2])
  for keep in maps:
   for i in range(20):
    pl=[rng.randrange(201) for _ in range(count)];gt=[rng.choice([-1,*range(n)]) for _ in range(p)]
    add(p,n,keep,gt,pl,[11+3*j for j in range(n)] if i%3 else None,[None,0,42,99,100][i%5],'random')
   for pl,label in [(None,'absent'),([17]*count,'flat'),([17,17]+[90]*(count-2),'ref-tie'),([90,17,17]+[90]*(count-3),'alt-tie')]:
    for gq in [None,0,42]:
     add(p,n,keep,[-1]*p,pl,[12]*n,gq,label)
# Missing PL falls back to original allele identities, including partial calls.
for p in [4,6]:
 for keep in [[0],[0,1],[0,2],[0,2,1]]:
  for gt in [[0]*p,[1]*p,[2]*p,[None]*p,[0,1,2]+[-1]*(p-3)]:
   gt=[-1 if a is None else a for a in gt]
   for gq in [None,0,42]:add(p,3,keep,gt,None,None,gq,'absent-original-gt')
# Explicit minimum second-best gap of 1 and GQ 99/100/145, plus non-normalized input.
for p in [4,6]:
 for gap in [1,99,100,145]:
  for best in [0,1]:
   count=math.comb(3+p-1,p);pl=[17+gap]*count;pl[best]=17
   add(p,3,[0,1],[0]*p,pl,[12,6,3],None,'gq-boundary')
# Check the GT no-call decision at the floating-point GQ=1 boundary.
for p in [4,6]:
 for offset in range(101):
  count=math.comb(3+p-1,p);pl=[offset+1]*count;pl[0]=offset
  add(p,3,[0,1],[0]*p,pl,[12,6,3],None,'gq-one-offset')
valid=len(cases)
for p in [4,6]:add(p,3,[0,1],[0,1]+[0]*(p-2),[0,10,20],[12,6,3],42,'malformed-pl')
text='\n'.join(cases)+'\n';original=run(['java','-XX:-UsePerfData','-cp',str(J)+os.pathsep+str(O),'SubsetProbe'],input=text).splitlines();rust=run([O/'probe'],input=text).splitlines();assert len(original)==len(rust)==len(cases)
differences=[{'case':cases[i],'label':labels[i],'original':a,'rust':b} for i,(a,b) in enumerate(zip(original,rust)) if a!=b and i<valid]
(O/'differences.json').write_text(json.dumps(differences,indent=2)+'\n');assert not differences,differences[:3]
for line in rust[valid:]:assert line=='REJECT'
report={'valid_comparisons':valid,'groups':{k:labels[:valid].count(k) for k in sorted(set(labels[:valid]))},'malformed_length_observations':[{'input':cases[i],'original':original[i],'rust':rust[i]} for i in range(valid,len(cases))],'jar_sha256':sha,'input_sha256':hashlib.sha256(text.encode()).hexdigest(),'matched_output_sha256':hashlib.sha256(('\n'.join(rust[:valid])+'\n').encode()).hexdigest(),'scope':'AlleleSubsettingUtils USE_PLS_TO_ASSIGN with nominal ordinary labels; no DP, sequence, posterior model or file workflows.'}
(O/'results.json').write_text(json.dumps(report,indent=2)+'\n');print(json.dumps(report))
