#!/usr/bin/env python3
"""Pinned Java APIs independently exercise formatting and likelihood-derived ExcessHet."""
import argparse,hashlib,itertools,json,os,pathlib,random,subprocess
R=pathlib.Path(__file__).resolve().parents[1];p=argparse.ArgumentParser();p.add_argument('--out',required=True,type=pathlib.Path);a=p.parse_args();O=a.out.resolve();O.mkdir(parents=True,exist_ok=False)
J=R/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar';PIN='882e180707e0e6887885853fc486fa54098620fe9a80bdcdaaa655c7e3861365';assert hashlib.sha256(J.read_bytes()).hexdigest()==PIN

def ok(cmd,stdin=None,env=None):
 r=subprocess.run(list(map(str,cmd)),input=stdin,env=env,capture_output=True,text=True,timeout=120);assert r.returncode==0,(cmd,r.stderr[-3000:]);return r.stdout
j=O/'InfoProbe.java';j.write_text('''import java.util.*;import htsjdk.variant.vcf.VCFEncoder;import htsjdk.variant.variantcontext.*;import org.broadinstitute.hellbender.tools.walkers.annotator.ExcessHet;
class InfoProbe{public static void main(String[] args){Locale.setDefault(Locale.US);Scanner s=new Scanner(System.in);Allele r=Allele.create("A",true),a=Allele.create("T",false);while(s.hasNext()){String mode=s.next();if(mode.equals("D")){System.out.println(VCFEncoder.formatVCFDouble(s.nextDouble()));}else{List<Genotype> gs=new ArrayList<>();for(int i=0;i<2;i++){int[] pl={s.nextInt(),s.nextInt(),s.nextInt()};gs.add(new GenotypeBuilder("S"+i,Arrays.asList(r,a)).PL(pl).make());}var vc=new VariantContextBuilder("probe","chr1",1,1,Arrays.asList(r,a)).genotypes(gs).make();System.out.println(new ExcessHet().annotate(null,vc,null).get("ExcessHet"));}}}}
''')
rs=O/'info_probe.rs';rs.write_text('#[path='+json.dumps(str(R/'src/bounded_annotations.rs'))+'] mod annotations;\nuse std::io::{self,BufRead};fn main(){for l in io::stdin().lock().lines(){let l=l.unwrap();let v:Vec<_>=l.split_whitespace().collect();let out=if v[0]=="D"{annotations::vcf_double(v[1].parse().unwrap())}else{let pl=std::array::from_fn(|i|std::array::from_fn(|j|v[1+3*i+j].parse().unwrap()));annotations::excess_het(&pl)};println!("{}",out.unwrap());}}\n')
ok(['java','-XX:-UsePerfData','-m','jdk.compiler/com.sun.tools.javac.Main','-proc:none','-cp',J,j]);env=dict(os.environ,CARGO_HOME=str(R/'.cargo'),RUSTUP_HOME=str(R/'.rustup'));ok([R/'.cargo/bin/rustc','--edition=2024',rs,'-o',O/'info_probe'],env=env)
values=['0','-0.0','1.375','-1.275','0.9995','0.009995','1e-20','-1e-20','1e-21','-1e-21','1000','-1000','-9.9995']
for i in range(1,2000):values.extend([f'{i/1000:.3f}',f'-{i/10000:.4f}'])
rng=random.Random(20261124)
values += [format(rng.uniform(-1000,1000),'.16g') for _ in range(300)]
cases=['D '+v for v in values]
triples=[t for t in itertools.product(range(6),repeat=3) if 0 in t]
triples += [(0,0,10000),(10000,0,0),(0,10000,0),(0,10000,10000),(10000,0,10000),(10000,10000,0)]
for left,right in itertools.product(triples,repeat=2):cases.append('H '+' '.join(map(str,left+right)))
boundary=['H 80 0 80 3 0 3','H 80 0 80 4 0 4'];cases.extend(boundary)
stdin='\n'.join(cases)+'\n';gold=ok(['java','-XX:-UsePerfData','-cp',str(O)+os.pathsep+str(J),'InfoProbe'],stdin).splitlines();rust=ok([O/'info_probe'],stdin,{'PATH':''}).splitlines();assert len(gold)==len(rust)==len(cases)
for c,g,r in zip(cases,gold,rust):assert g==r,(c,g,r)
assert gold[-2:]==['0.0000','1.7609']
trace='\n'.join(c+'\t'+g for c,g in zip(cases,gold))+'\n';(O/'trace.tsv').write_text(trace)
report=dict(jar_sha256=PIN,formatting_cases=len(values),excess_het_cases=len(triples)**2+len(boundary),boundary_results=[dict(input=c,output=g) for c,g in zip(boundary,gold[-2:])],trace_sha256=hashlib.sha256(trace.encode()).hexdigest(),trace_generation='Pinned script, seed20261124; normalized PL triples0..5 plus extreme ties',format_examples=[dict(input=v,output=g) for v,g in zip(values[:13],gold[:13])],excess_het_outputs=sorted(set(gold[len(values):])))
(O/'verification.json').write_text(json.dumps(report,indent=2)+'\n');print(f'{len(values)} exact VCF formatting cases; {len(triples)**2+len(boundary)} exact ExcessHet cases')
