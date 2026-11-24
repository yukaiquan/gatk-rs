#!/usr/bin/env python3
"""QD/MQ: genuine producer input, diagnostic command cases, and independent component oracle."""
import argparse, hashlib, json, os, pathlib, subprocess, random
R=pathlib.Path(__file__).resolve().parents[1]
p=argparse.ArgumentParser();p.add_argument('--fixture',type=pathlib.Path,default=R/'tests/work/native-strands/forward');p.add_argument('--out',required=True,type=pathlib.Path);a=p.parse_args()
F=a.fixture.resolve();O=a.out.resolve();O.mkdir(parents=True,exist_ok=False)
J=R/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar';EX=R/'target/debug/examples/native_joint_dev';PY=R/'upstream/csi-oracle-venv/bin/python'
PIN='882e180707e0e6887885853fc486fa54098620fe9a80bdcdaaa655c7e3861365';assert hashlib.sha256(J.read_bytes()).hexdigest()==PIN
manifest=json.loads((F.parent/'prepared.json').read_text())[F.name]['hashes']
for n,h in manifest.items():assert hashlib.sha256((F/n).read_bytes()).hexdigest()==h

def run(cmd,env=None,stdin=None):return subprocess.run(list(map(str,cmd)),input=stdin,env=env,capture_output=True,text=True,timeout=120)
def ok(cmd,env=None,stdin=None):
 r=run(cmd,env,stdin);assert r.returncode==0,(cmd,r.stderr[-3000:]);return r.stdout

def java(tool,d,*args):
 r=run(['java','-XX:-UsePerfData','-Xmx512m','-jar',J,tool,'-R',F/'ref.fa',*args]);(d/(tool+'.stderr')).write_text(r.stderr);assert r.returncode==0,r.stderr[-3000:]
def parse(path):
 lines=[l for l in path.read_text().splitlines() if not l.startswith('#')];assert len(lines)==1
 f=lines[0].split('\t');return dict(base=f[:7],info=dict(x.split('=',1) for x in f[7].split(';')),format=f[8],samples=[dict(zip(f[8].split(':'),s.split(':'))) for s in f[9:]])
def snp_change(text,transform):
 out=[];changed=False
 for l in text.splitlines():
  if not l.startswith('#') and l.split('\t')[4]!='<NON_REF>':
   f=l.split('\t');info=dict(x.split('=',1) for x in f[7].split(';'));v=dict(zip(f[8].split(':'),f[9].split(':')));transform(info,v);f[7]=';'.join(k+'='+val for k,val in info.items());f[9]=':'.join(v[k] for k in f[8].split(':'));l='\t'.join(f);changed=True
  out.append(l)
 assert changed;return '\n'.join(out)+'\n'

def ref_depth(text,dp):
 out=[];changed=False
 for l in text.splitlines():
  if not l.startswith('#'):
   f=l.split('\t');end=int(f[7].split('=')[1]) if f[7].startswith('END=') else int(f[1])
   if int(f[1])<=451<=end:
    v=dict(zip(f[8].split(':'),f[9].split(':')));v['DP']=v['MIN_DP']=str(dp);f[9]=':'.join(v[k] for k in f[8].split(':'));l='\t'.join(f);changed=True
  out.append(l)
 assert changed;return '\n'.join(out)+'\n'
reports=[]
def compare(d,producer=False,refuse=False):
 hashes={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in [d/'A.g.vcf',d/'B.g.vcf']}
 java('CombineGVCFs',d,'-V',d/'A.g.vcf','-V',d/'B.g.vcf','-O',d/'original.g.vcf')
 java('GenotypeGVCFs',d,'-V',d/'original.g.vcf','-O',d/'original.vcf')
 gold=parse(d/'original.vcf');before=set(d.iterdir());r=run([EX,F/'ref.fa',d/'A.g.vcf',d/'B.g.vcf',d/'rust.vcf'],{'PATH':''})
 if refuse:
  assert r.returncode==2 and 'QD >=35' in r.stderr and set(d.iterdir())==before,(d,r)
  actual=None
 else:
  assert r.returncode==0,(d,r.stderr);actual=parse(d/'rust.vcf')
  assert actual['base']==gold['base'] and actual['samples']==gold['samples'] and actual['format']==gold['format'],(d,actual,gold)
  assert actual['info']=={k:gold['info'][k] for k in actual['info']},(d,actual,gold)
  assert set(actual['info'])=={'AC','AF','AN','DP','FS','SOR','MQ','QD','MLEAC','MLEAF','BaseQRankSum','MQRankSum','ReadPosRankSum','ExcessHet'}
  ok([PY,'-c','import pysam,sys;assert len(list(pysam.VariantFile(sys.argv[1])))==1',d/'rust.vcf'])
 for n,h in hashes.items():assert hashlib.sha256((d/n).read_bytes()).hexdigest()==h
 reports.append(dict(case=d.name,unmodified_producer=producer,input_hashes=hashes,original=gold,rust=actual,refused=refuse,error=r.stderr.strip()))
# Create a new ordinary synthetic BAM: reference-support reads MAPQ40, alternate-support MAPQ60.
d=O/'producer_mixed_mq';d.mkdir();ok([PY,'-c','''import pysam,sys
src,dst=sys.argv[1:];f=pysam.AlignmentFile(src,"rb");o=pysam.AlignmentFile(dst,"wb",header=f.header)
for read in f:
 read.mapping_quality=40 if read.query_sequence[450-read.reference_start]=="T" else 60
 o.write(read)
o.close();f.close();pysam.index(dst)
''',F/'A.bam',d/'A.bam'])
java('HaplotypeCaller',d,'-I',d/'A.bam','-ERC','GVCF','-L','chr1:300-560','-O',d/'A.g.vcf')
(d/'B.g.vcf').write_bytes((F/'B.g.vcf').read_bytes());compare(d,producer=True)
assert reports[-1]['original']['info']['MQ']=='50.99'
source=(F/'A.g.vcf').read_text();b=(F/'B.g.vcf').read_text()
# Vary reference sample depth (hence final INFO/DP) while holding raw MQ count fixed.
for depth in [24,48,72]:
 d=O/f'fixed_raw_ref_dp{depth}';d.mkdir();(d/'A.g.vcf').write_text(source.replace('RAW_MQandDP=86400,24','RAW_MQandDP=62400,24'));(d/'B.g.vcf').write_text(ref_depth(b,depth));compare(d)
 assert reports[-1]['rust']['info']['MQ']=='50.99' and reports[-1]['rust']['info']['QD']=='19.04'
# One alternate read exercises AD fallback; two exercises the restricted-depth path.
for alt in [1,2]:
 d=O/f'alt_depth_{alt}';d.mkdir()
 def change(info,v):
  info['DP']='10';info['RAW_MQandDP']='36000,10';v['DP']='10';v['AD']=f'{10-alt},{alt},0';v['SB']=f'{10-alt},0,{alt},0';v['PL']='200,0,200,501,501,1002'
 (d/'A.g.vcf').write_text(snp_change(source,change));(d/'B.g.vcf').write_text(b);compare(d)
# The raw/rounded threshold distinction must not be implemented with displayed QUAL or QD.
for pl,refuse in [(848,False),(849,True),(1100,True)]:
 d=O/f'qd_threshold_pl{pl}';d.mkdir()
 def change(info,v):v['PL']=f'{pl},0,{pl},1200,1300,2000'
 (d/'A.g.vcf').write_text(snp_change(source,change));(d/'B.g.vcf').write_text(b);compare(d,refuse=refuse)
 if not refuse:assert reports[-1]['rust']['info']['QD']=='35.00'
# Independent direct annotation APIs cover two variant samples without admitting them to the CLI.
java_src=O/'DepthProbe.java';java_src.write_text('''import java.util.*;import htsjdk.variant.variantcontext.*;
import org.broadinstitute.hellbender.tools.walkers.annotator.*;
import org.broadinstitute.hellbender.utils.Utils;
class DepthProbe { public static void main(String[] args) { Locale.setDefault(Locale.US);Utils.resetRandomGenerator();Scanner in=new Scanner(System.in);Allele r=Allele.create("A",true),a=Allele.create("T",false);while(in.hasNextDouble()) {double q=in.nextDouble();String raw=in.next();int dp=in.nextInt();List<Genotype> gs=new ArrayList<>();for(int i=0;i<2;i++){String gt=in.next();int x=in.nextInt(),y=in.nextInt();List<Allele> alleles=gt.equals("0/0")?Arrays.asList(r,r):gt.equals("1/1")?Arrays.asList(a,a):Arrays.asList(r,a);gs.add(new GenotypeBuilder("S"+i,alleles).AD(new int[]{x,y}).DP(x+y).make());}VariantContext vc=new VariantContextBuilder("probe","chr1",1,1,Arrays.asList(r,a)).genotypes(gs).log10PError(-q/10).attribute("RAW_MQandDP",raw).attribute("DP",dp).make();System.out.println(QualByDepth.getDepth(vc.getGenotypes(),null)+"\\t"+new QualByDepth().annotate(null,vc,null).get("QD")+"\\t"+new RMSMappingQuality().finalizeRawData(vc,vc).get("MQ")+"\\t"+Double.toString(vc.getPhredScaledQual()));}}}
''')
rs=O/'depth_probe.rs';rs.write_text('#[path='+json.dumps(str(R/'native-gvcf-oracle/depth_annotations.rs'))+'] mod depth;\nuse std::io::{self,BufRead};fn main(){for l in io::stdin().lock().lines(){let l=l.unwrap();let v:Vec<_>=l.split_whitespace().collect();let q=v[0].parse().unwrap();let s=std::array::from_fn(|i|depth::Sample{gt:v[3+i*3],ad:[v[4+i*3].parse().unwrap(),v[5+i*3].parse().unwrap()]});println!("{}\\t{}",depth::qd(q,&s).unwrap_or_else(|_|"REFUSE".into()),depth::mq(v[1]).unwrap());}}\n')
ok(['java','-XX:-UsePerfData','-m','jdk.compiler/com.sun.tools.javac.Main','-proc:none','-cp',J,java_src]);env=dict(os.environ,CARGO_HOME=str(R/'.cargo'),RUSTUP_HOME=str(R/'.rustup'));ok([R/'.cargo/bin/rustc','--edition=2024',rs,'-o',O/'depth_probe'],env)
cases=['100 62400,24 24 0/1 9 1 0/1 8 2','100 62400,24 48 0/1 9 1 0/1 9 1','100 62400,24 96 0/1 9 1 0/0 8 2','349.9 86400,24 48 0/1 9 1 0/0 12 12','350 86400,24 48 0/1 9 1 0/0 12 12','450 86400,24 48 0/1 9 1 0/0 12 12']
cases += [f'{q} 1,64 48 0/1 1 1 0/0 12 12' for q in [2.01,5.35,5.37,69.99,20.01,20.03]]
# Decimal half boundaries plus deterministic unrelated raw moments/depths.
for i in range(1,3500):
 cases.append(f'{(2*i+1)/100:.2f} 62400,24 48 0/1 1 1 0/0 12 12')
rng=random.Random(20261124)
for _ in range(300):
 count=rng.randint(1,200);sq=rng.randint(0,min(1_000_000,count*254*254));depth=rng.randint(2,200);qual=rng.uniform(.1,34)*depth
 cases.append(f'{qual:.12f} {sq},{count} 96 0/1 {depth-1} 1 0/0 12 12')
stdin='\n'.join(cases)+'\n';gold=ok(['java','-XX:-UsePerfData','-cp',str(O)+os.pathsep+str(J),'DepthProbe'],stdin=stdin).splitlines();assert len(gold)==len(cases)
# VC stores log10 error. Supply its actual decoded QUAL to both annotation functions;
# re-dividing an arbitrary decimal Q by 10 and multiplying back can change one ULP.
effective=''.join(g.split('\t')[3]+' '+c.split(' ',1)[1]+'\n' for c,g in zip(cases,gold))
rust=ok([O/'depth_probe'],{'PATH':''},effective).splitlines();assert len(rust)==len(cases);components=[]
for i,(c,g,r) in enumerate(zip(cases,gold,rust)):
 depth,qd,mq,effective_qual=g.split('\t');rq,rm=r.split('\t');assert mq==rm
 if i not in [4,5]:assert qd==rq,(c,g,r)
 else:assert rq=='REFUSE'
 components.append(dict(input=c,effective_qual=effective_qual,java_depth=depth,java_qd=qd,java_mq=mq,rust_qd=rq,rust_mq=rm))
assert [c['java_depth'] for c in components[:2]]==['10','20'];assert [c['java_qd'] for c in components[3:6]]==['34.99','25.36','28.73']
for n,h in manifest.items():assert hashlib.sha256((F/n).read_bytes()).hexdigest()==h
trace=json.dumps(components,indent=2)+'\n';(O/'component-trace.json').write_text(trace)
summary=dict(count=len(components),exact_ordinary_pairs=len(components)-2,high_qd_refusals=2,trace_sha256=hashlib.sha256(trace.encode()).hexdigest(),generation='6 semantic cases +6 rounding cases +3499 decimal half-boundary cases +300 random cases seed20261124',examples=components[:12])
(O/'verification.json').write_text(json.dumps(dict(jar_sha256=PIN,source_hashes=manifest,command_cases=reports,component_summary=summary),indent=2)+'\n')
print(f'{len(reports)} command differentials including 2 high-QD refusals; {len(components)} independent component comparisons')
