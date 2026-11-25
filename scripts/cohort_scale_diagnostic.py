#!/usr/bin/env python3
"""Artificial 6/12/32-sample diagnostics, NOT producer-contract admission.
No BAM, caller, real reference, or rewritten producer identity. Private kernels
are compiled verbatim into a scratch probe with local diagnostic wrappers only.
"""
import argparse, ast, hashlib, json, os, pathlib, random, subprocess
from decimal import Decimal, ROUND_HALF_UP
R=pathlib.Path(__file__).resolve().parents[1]
p=argparse.ArgumentParser();p.add_argument('--out',type=pathlib.Path,required=True);a=p.parse_args()
O=a.out.resolve();O.mkdir(parents=True,exist_ok=False)
J=R/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar'
PIN='882e180707e0e6887885853fc486fa54098620fe9a80bdcdaaa655c7e3861365'
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
assert sha(J)==PIN
commands=[]
def run(cmd,stdin=None,env=None):
 q=subprocess.run(list(map(str,cmd)),input=stdin,text=True,capture_output=True,timeout=180,env=env)
 commands.append(dict(command=list(map(str,cmd)),returncode=q.returncode))
 assert q.returncode==0,(cmd,q.stderr[-4000:]);return q.stdout
# Reuse the independently pinned annotator probe; no previous fixtures execute.
t=ast.parse((R/'native-gvcf-oracle/verify_cohort_components.py').read_text())
java=next(n.value.args[0].value for n in t.body if isinstance(n,ast.Expr) and isinstance(n.value,ast.Call) and isinstance(n.value.func,ast.Attribute) and isinstance(n.value.func.value,ast.Name) and n.value.func.value.id=='j' and n.value.func.attr=='write_text')
(O/'ThreeProbe.java').write_text(java)
run(['java','-XX:-UsePerfData','-m','jdk.compiler/com.sun.tools.javac.Main','-proc:none','-cp',J,O/'ThreeProbe.java'])
mods=[('af','joint-oracle/site-qual/model.rs','pub fn probe(s:&[Evidence])->Result<Posterior,&\'static str>{calculate_mode(s,0.01)}'),('info','src/bounded_annotations.rs','pub fn probe(s:&[[u32;3]])->Result<String,&\'static str>{excess_het_samples(s)}'),('depth','native-gvcf-oracle/depth_annotations.rs','pub fn probe(q:f64,s:&[Sample])->Result<f64,&\'static str>{raw_qd_samples(q,s)}')]
source_hashes={path:sha(R/path) for _,path,_ in mods}
rs=''
for mod,path,wrapper in mods:
 source=(R/path).read_text();rs+='#[allow(dead_code)] mod '+mod+' {\n'+source.replace('//!','//')+'\n'+wrapper+'\n}\n'
rs+='''use std::io::{self,BufRead};fn main(){for l in io::stdin().lock().lines(){let l=l.unwrap();let v:Vec<_>=l.split_whitespace().collect();let n:usize=v[1].parse().unwrap();assert!([6,12,32].contains(&n));match v[0]{"A"=>{let s:Vec<_>=(0..n).map(|k|af::Evidence::Present{depth:24,pl:std::array::from_fn(|i|v[2+6*k+i].parse().unwrap())}).collect();assert!(af::calculate_cohort(&s).is_err());let q=af::probe(&s).unwrap();println!("{:.9} {:.9} {}",q.qual,q.snp_qual,q.mle_snp_count);},"E"=>{let s:Vec<_>=(0..n).map(|k|std::array::from_fn(|i|v[2+3*k+i].parse().unwrap())).collect();assert!(info::excess_het_cohort(&s).is_err());println!("{}",info::probe(&s).unwrap());},"Q"=>{let q:f64=v[2].parse().unwrap();let s:Vec<_>=(0..n).map(|k|depth::Sample{gt:v[3+3*k],ad:[v[4+3*k].parse().unwrap(),v[5+3*k].parse().unwrap()]}).collect();assert!(depth::raw_qd_cohort(q,&s).is_err());let raw=depth::probe(q,&s).unwrap();println!("{:.0} {}",q/raw,depth::decimal_two(raw).unwrap());},_=>panic!("mode")}}}'''
(O/'probe.rs').write_text(rs)
env=dict(os.environ,CARGO_HOME=str(R/'.cargo'),RUSTUP_HOME=str(R/'.rustup'))
run([R/'.cargo/bin/rustc','--edition=2024',O/'probe.rs','-o',O/'probe'],env=env)
def compare(cs):
 text='\n'.join(cs)+'\n'
 gold=run(['java','-XX:-UsePerfData','-cp',str(O)+':'+str(J),'ThreeProbe'],text).splitlines()
 got=run([O/'probe'],text,{'PATH':''}).splitlines();assert len(gold)==len(got)==len(cs)
 return [dict(input=c,original=g,rust=r,match=g==r) for c,g,r in zip(cs,gold,got)]
rng=random.Random(6301232);cs=[]
for n in [6,12,32]:
 for k in [1,2,n//2,n]:
  pls=[[80,0,80,100,100,160] if i<k else [0,60,600,60,600,600] for i in range(n)]
  for x in [pls,pls[::-1]]:cs.append('A '+str(n)+' '+' '.join(map(str,sum(x,[]))))
 for _ in range(30):
  pls=[]
  for i in range(n):
   x=[rng.randrange(121) for _ in range(6)];m=min(x);pls.append([v-m for v in x])
  cs.append('A '+str(n)+' '+' '.join(map(str,sum(pls,[]))))
 for _ in range(40):cs.append('E '+str(n)+' '+' '.join(map(str,sum([rng.choice([[0,80,160],[80,0,80],[160,80,0],[3,0,3],[4,0,4],[0,0,0]]) for i in range(n)],[]))))
 for k in [1,2,n//2,n]:
  s=[('0/1',9,1) if i<k else ('0/0',10,0) for i in range(n)];cs.append('Q '+str(n)+' 100 '+' '.join(str(v) for x in s for v in x))
  s[0]=('0/1',8,2);cs.append('Q '+str(n)+' 100 '+' '.join(str(v) for x in s for v in x))
components=compare(cs)
# Independent artificial plain gVCFs, honestly labeled; fixed short toy reference.
seq='ACGT'*25;ref=O/'toy.fa';ref.write_text('>toy\n'+seq+'\n');(O/'toy.fa.fai').write_text('toy\t100\t5\t100\t101\n');(O/'toy.dict').write_text('@HD\tVN:1.6\n@SQ\tSN:toy\tLN:100\tM5:'+hashlib.md5(seq.encode()).hexdigest()+'\n')
header='''##fileformat=VCFv4.2
##source=gatkrs-artificial-cohort-diagnostic
##contig=<ID=toy,length=100>
##ALT=<ID=NON_REF,Description="Any unrepresented allele">
##INFO=<ID=END,Number=1,Type=Integer,Description="Block end">
##INFO=<ID=DP,Number=1,Type=Integer,Description="Depth">
##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allele depth">
##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Depth">
##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="Quality">
##FORMAT=<ID=MIN_DP,Number=1,Type=Integer,Description="Minimum depth">
##FORMAT=<ID=PL,Number=G,Type=Integer,Description="Likelihoods">
'''
def rows(path):return [l for l in path.read_text().splitlines() if not l.startswith('#')]
def parse(l):
 f=l.split('\t');return f,dict(v.split('=',1) for v in f[7].split(';') if '=' in v),[dict(zip(f[8].split(':'),x.split(':'))) for x in f[9:]]
cases=[];guards=[]
for n in [6,12,32]:
 for k in [1,n//2]:
  d=O/f'n{n}-k{k}';d.mkdir();inputs=[];expected=[]
  for i in range(n):
   name=f'S{i:02}';dp=10+2*(i%5);variant=i<k;pl=[80,0,80,100,100,160] if variant else [0,60,600,60,600,600];ad=[dp//2,dp//2,0] if variant else [dp,0,0];expected.append((pl,ad,dp))
   x=d/(name+'.g.vcf');lines=[header+'#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t'+name]
   lines.append(f'toy\t1\t.\tA\t<NON_REF>\t.\t.\tEND=48\tGT:DP:GQ:MIN_DP:PL\t0/0:{dp}:60:{dp}:0,60,600')
   if variant:lines.append(f'toy\t49\t.\tA\tC,<NON_REF>\t80\t.\tDP={dp}\tGT:AD:DP:GQ:PL\t0/1:{dp//2},{dp//2},0:{dp}:80:80,0,80,100,100,160')
   else:lines.append(f'toy\t49\t.\tA\t<NON_REF>\t.\t.\tEND=49\tGT:DP:GQ:MIN_DP:PL\t0/0:{dp}:60:{dp}:0,60,600')
   lines.append(f'toy\t50\t.\tC\t<NON_REF>\t.\t.\tEND=100\tGT:DP:GQ:MIN_DP:PL\t0/0:{dp}:60:{dp}:0,60,600');x.write_text('\n'.join(lines)+'\n');inputs.append(x)
  prior=None
  for label,order in [('forward',inputs),('reverse',inputs[::-1])]:
   merged=d/(label+'.merged.g.vcf');final=d/(label+'.final.vcf')
   for tool,extra in [('CombineGVCFs',sum([['-V',x] for x in order],[])+['-O',merged]),('GenotypeGVCFs',['-V',merged,'-O',final])]:run(['java','-XX:-UsePerfData','-Xmx512m','-jar',J,tool,'-R',ref,*extra,'--create-output-variant-index','false'])
   mr=rows(merged);fr=rows(final);assert len(fr)==1
   samples=next(l for l in merged.read_text().splitlines() if l.startswith('#CHROM')).split('\t')[9:];assert samples==[f'S{i:02}' for i in range(n)]
   mf,mi,ms=parse(next(l for l in mr if l.split('\t')[1]=='49'));ff,fi,fs=parse(fr[0]);assert ff[1:5]==['49','.','A','C']
   for i,(pl,ad,dp) in enumerate(expected):
    assert list(map(int,ms[i]['PL'].split(',')))==pl
    assert int(ms[i]['DP'])==dp
    assert fs[i]['PL']==','.join(map(str,pl[:3])) and fs[i]['AD']==','.join(map(str,ad[:2])) and int(fs[i]['DP'])==dp
    assert fs[i]['GT']==('0/1' if i<k else '0/0') and int(fs[i]['GQ'])==(80 if i<k else 60)
   assert int(fi['AC'])==k and int(fi['AN'])==2*n and int(fi['DP'])==sum(e[2] for e in expected)
   if prior is not None:assert prior==(mr,fr)
   prior=(mr,fr)
   ac='A '+str(n)+' '+' '.join(map(str,sum([e[0] for e in expected],[])))
   ec='E '+str(n)+' '+' '.join(map(str,sum([e[0][:3] for e in expected],[])))
   cp=compare([ac,ec]);components.extend(cp)
   assert fi['MLEAC']==cp[0]['original'].split()[2] and fi['ExcessHet']==cp[1]['original']
   # Test production decimal formatting and QD against actual CLI, not fixed guesses.
   rawqual=cp[0]['rust'].split()[0]
   assert str(Decimal(rawqual).quantize(Decimal('0.01'),rounding=ROUND_HALF_UP))==ff[5]
   qc='Q '+str(n)+' '+rawqual+' '+' '.join(str(v) for i,e in enumerate(expected) for v in [('0/1' if i<k else '0/0'),e[1][0],e[1][1]])
   qp=compare([qc]);components.extend(qp);assert qp[0]['match'] and qp[0]['rust'].split()[1]==fi['QD']
   assert fi['AF']==fi['MLEAF'] and fi['MLEAC']==str(k)
   # InbreedingCoeff is observed, not fabricated by the Rust diagnostic.
   assert ('InbreedingCoeff' in fi)==(n in [12,32])
   cases.append(dict(n=n,contributors=k,order=label,merged_rows=mr,final_rows=fr,input_hashes={x.name:sha(x) for x in inputs},components=cp,qual_delta=float(ff[5])-float(cp[0]['original'].split()[0])))
  for tool,extra in [('CombineGVCFs',sum([['-V',x] for x in inputs],[])),('GenotypeGVCFs',['-V',d/'forward.merged.g.vcf'])]:
   out=d/(tool+'.refused.vcf');cmd=[R/'target/debug/gatkrs',tool,'--rust-experimental','true','--rust-cohort-size',str(n),'-R',ref,*extra,'-O',out,'--create-output-variant-index','false'];q=subprocess.run(list(map(str,cmd)),text=True,capture_output=True,env={'PATH':''});assert q.returncode!=0 and not out.exists();guards.append(dict(tool=tool,n=n,error=q.stderr.strip()))
report=dict(jar_sha256=PIN,source_hashes=source_hashes,components=components,cases=cases,guards=guards,commands=commands,scope='Artificial gVCF CLI oracle and private-kernel diagnostics only; no producer admission or Rust end-to-end claim',component_mismatches=[x for x in components if not x['match']])
(O/'results.json').write_text(json.dumps(report,indent=2)+'\n');print('DONE',len(cases),'CLI cases',len(components),'component comparisons',len(report['component_mismatches']),'mismatches',flush=True)

assert source_hashes == {path:sha(R/path) for _,path,_ in mods}, "kernel source changed during run"
assert not report["component_mismatches"], "component differences saved in results.json"
