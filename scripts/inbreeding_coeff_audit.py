#!/usr/bin/env python3
"""Hand-written numerical genotypes vs pinned original annotator; no BAM/caller."""
import argparse,hashlib,json,os,pathlib,random,subprocess
R=pathlib.Path(__file__).resolve().parents[1]
p=argparse.ArgumentParser();p.add_argument('--out',type=pathlib.Path,required=True);a=p.parse_args();O=a.out.resolve();O.mkdir(parents=True,exist_ok=False)
J=R/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar';PIN='882e180707e0e6887885853fc486fa54098620fe9a80bdcdaaa655c7e3861365'
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest();assert sha(J)==PIN

def ok(cmd,stdin=None,env=None):
 q=subprocess.run(list(map(str,cmd)),input=stdin,text=True,capture_output=True,timeout=120,env=env);assert q.returncode==0,(cmd,q.stderr[-3000:]);return q.stdout
(O/'ICProbe.java').write_text('''import java.util.*;import htsjdk.variant.variantcontext.*;import org.broadinstitute.hellbender.tools.walkers.annotator.*;import org.broadinstitute.hellbender.utils.GenotypeUtils;
class ICProbe {public static void main(String[] args){Locale.setDefault(Locale.US);Scanner s=new Scanner(System.in);Allele r=Allele.create("A",true),a=Allele.create("C",false);while(s.hasNextInt()){int n=s.nextInt(),founders=s.nextInt();var gs=new ArrayList<Genotype>();for(int i=0;i<n;i++){String gt=s.next(),pl=s.next(),gq=s.next();var als=gt.equals("R")?List.of(r,r):gt.equals("H")?List.of(r,a):gt.equals("A")?List.of(a,a):List.of(Allele.NO_CALL,Allele.NO_CALL);var b=new GenotypeBuilder("S"+i,als);if(!pl.equals("."))b.PL(Arrays.stream(pl.split(",")).mapToInt(Integer::parseInt).toArray());if(!gq.equals("."))b.GQ(Integer.parseInt(gq));gs.add(b.make());}var vc=new VariantContextBuilder("artificial","toy",1,1,List.of(r,a)).genotypes(gs).make();var selected=gs.subList(0,founders);long count=selected.stream().filter(g->GenotypeUtils.isCalledAndDiploidWithLikelihoodsOrWithGQ(g)||GenotypeUtils.isDiploidWithLikelihoods(g)).count();try{Set<String> ids=new HashSet<>();for(int i=0;i<founders;i++)ids.add("S"+i);var result=new InbreedingCoeff(ids).annotate(null,vc,null);System.out.println(count+" "+result.getOrDefault("InbreedingCoeff","."));}catch(IllegalStateException e){System.out.println("ERROR");}}}}
''')
rs='#[path='+json.dumps(str(R/'src/inbreeding_coeff.rs'))+'] mod ic;\n'+'''use std::io::{self,BufRead};fn main(){for l in io::stdin().lock().lines(){let l=l.unwrap();let v:Vec<_>=l.split_whitespace().collect();let n:usize=v[0].parse().unwrap();let founders:usize=v[1].parse().unwrap();let v=&v[1..];let s:Vec<_>=(0..n).map(|i|ic::Sample{call:match v[1+3*i]{"R"=>ic::Call::Reference,"H"=>ic::Call::Heterozygous,"A"=>ic::Call::Alternate,_=>ic::Call::Uncalled},pl:if v[2+3*i]=="."{None}else{Some(v[2+3*i].split(',').map(|x|x.parse().unwrap()).collect::<Vec<_>>().try_into().unwrap())},gq:v[3+3*i].parse().ok()}).collect();match ic::annotate(&s[..founders]){Ok(x)=>println!("{} {}",x.informative_samples,x.value.unwrap_or(".".into())),Err(_)=>println!("ERROR")}}}'''
(O/'probe.rs').write_text(rs);ok(['java','-XX:-UsePerfData','-m','jdk.compiler/com.sun.tools.javac.Main','-proc:none','-cp',J,O/'ICProbe.java'])
env=dict(os.environ,CARGO_HOME=str(R/'.cargo'),RUSTUP_HOME=str(R/'.rustup'));ok([R/'.cargo/bin/rustc','--edition=2024',O/'probe.rs','-o',O/'probe'],env=env)
cases=[]
def add(label,s,founders=None):
 if founders is None:founders=len(s)
 cases.append(dict(label=label,input=str(len(s))+' '+str(founders)+' '+' '.join(' '.join(x) for x in s)))
ref=('R','0,60,600','.');het=('H','80,0,80','.');alt=('A','600,60,0','.')
for n in [0,1,6,9,10,11,12,32]:
 for name,sample in [('ref',ref),('het',het),('alt',alt),('flat-called',('H','0,0,0','.')),('flat-uncalled',('U','0,0,0','.')),('missing',('U','.','.'))]:add(f'{n}-{name}',[sample]*n)
 for k in [1,n//2]:
  if n and k<=n:
   s=[het]*k+[ref]*(n-k);add(f'{n}-mix{k}',s);add(f'{n}-mix{k}-reverse',s[::-1])
# Exactly nine likelihood-bearing samples; distinguish all missing/uncalled/GQ cases.
for s in [('U','.','.'),('R','.','.'),('H','.','.'),('U','.','99'),('U','0,0,0','.'),('R','.','0'),('R','.','1'),('R','.','99'),('H','.','20'),('A','.','20'),('R','0,60,600','0')]:
 add('threshold-'+str(s),[het]*4+[ref]*5+[s])
# Fixed twelve-column cohort: initial selected-founder gate versus usable evidence.
missing=('U','.','.')
for f in [9,10,12]:
 add('fixed12-initial-founders-'+str(f),[het]*6+[ref]*6,f)
for candidate in [('U','.','.'),('U','0,0,0','.'),('R','.','0'),('R','.','20'),('U','.','20'),('H','.','20'),('A','.','20')]:
 add('fixed12-nine-plus-'+str(candidate),[het]*4+[ref]*5+[candidate,missing,missing])
for usable in [9,10]:
 add('fixed12-usable-'+str(usable),[het]*4+[ref]*(usable-4)+[missing]*(12-usable))
# Numerically degenerate monomorphic limits and normalized/non-normalized PLs.
for pl in ['0,160,320','0,200,400','400,200,0','0,10000,10000','10000,10000,0','10000,0,10000','10,10,10','500,580,660']:
 add('limit-'+pl,[('U',pl,'.')]*10)
rng=random.Random(20261125)
for n in [9,10,11,12,32]:
 for i in range(150):
  s=[]
  for k in range(n):
   mode=rng.randrange(6)
   if mode==0:x=('U','.','.')
   elif mode==1:x=('R','.',str(rng.choice([0,1,10,20,60,99])))
   else:x=(rng.choice(['R','H','A','U']),','.join(str(rng.randrange(201)) for _ in range(3)),'.')
   s.append(x)
  add(f'random-{n}-{i}',s)
# Independent frozen whole-file results from prior 6/12/32 diagnostic.
frozen=json.loads((R/'docs/cohort-scale-diagnostic-results.json').read_text());frozen_checks=[]
for c in frozen['cases']:
 f=c['final_rows'][0].split('\t');info=dict(t.split('=',1) for t in f[7].split(';'));keys=f[8].split(':');s=[]
 for col in f[9:]:
  x=dict(zip(keys,col.split(':')));s.append(({'0/0':'R','0/1':'H','1/1':'A'}[x['GT']],x['PL'],x.get('GQ','.')))
 add(f'frozen-{c["n"]}-{c["contributors"]}-{c["order"]}',s);frozen_checks.append((len(cases)-1,info.get('InbreedingCoeff','.')))
stdin='\n'.join(c['input'] for c in cases)+'\n';gold=ok(['java','-XX:-UsePerfData','-cp',str(O)+':'+str(J),'ICProbe'],stdin).splitlines();rust=ok([O/'probe'],stdin,{'PATH':''}).splitlines();assert len(gold)==len(rust)==len(cases)
for c,g,r in zip(cases,gold,rust):c.update(original=g,rust=r,match=g==r)
for i,value in frozen_checks:assert gold[i].split()[1]==value,(i,value,gold[i]);cases[i]['frozen']=value
report=dict(jar_sha256=PIN,rust_source_sha256=sha(R/'src/inbreeding_coeff.rs'),frozen_sha256=sha(R/'docs/cohort-scale-diagnostic-results.json'),cases=cases,mismatches=[c for c in cases if not c['match']],scope='single concrete biallelic diploid variant; no founders/pedigree or CLI integration')
(O/'results.json').write_text(json.dumps(report,indent=2)+'\n');print(len(cases),'comparisons;',len(report['mismatches']),'mismatches');assert not report['mismatches']
