#!/usr/bin/env python3
"""Shared QD stream against original annotator and multi-record GenotypeGVCFs."""
import argparse,pathlib,subprocess,json,hashlib,os
R=pathlib.Path(__file__).resolve().parents[1];p=argparse.ArgumentParser();p.add_argument('--out',required=True,type=pathlib.Path);a=p.parse_args();O=a.out.resolve();O.mkdir(parents=True,exist_ok=False)
J=R/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar';PIN='882e180707e0e6887885853fc486fa54098620fe9a80bdcdaaa655c7e3861365';assert hashlib.sha256(J.read_bytes()).hexdigest()==PIN
EX=R/'target/debug/examples/qd_stream_dev'
def run(cmd,text=None,env=None):return subprocess.run(list(map(str,cmd)),input=text,capture_output=True,text=True,env=env,timeout=120)
def ok(cmd,text=None,env=None):
 r=run(cmd,text,env);assert r.returncode==0,(cmd,r.stderr[-3000:]);return r.stdout
def rows(p):return [l for l in p.read_text().splitlines() if not l.startswith('#')]
java=O/'QdStreamProbe.java';java.write_text('''import java.util.*;import htsjdk.variant.variantcontext.*;import org.broadinstitute.hellbender.utils.Utils;import org.broadinstitute.hellbender.tools.walkers.annotator.QualByDepth;
class QdStreamProbe {public static void main(String[] args){Locale.setDefault(Locale.US);Utils.resetRandomGenerator();Scanner in=new Scanner(System.in);while(in.hasNextLine()){String s=in.nextLine();if(s.equals("RESET")){Utils.resetRandomGenerator();System.out.println("RESET");}else if(s.equals("ERROR")){try{new QualByDepth().annotate(null,null,null);throw new RuntimeException("expected error");}catch(IllegalArgumentException|NullPointerException e){System.out.println("ERROR");}}else if(s.equals("SKIP")){Allele r=Allele.create("A",true),a=Allele.create("T",false);VariantContext vc=new VariantContextBuilder("probe","chr1",1,1,Arrays.asList(r,a)).genotypes(new GenotypeBuilder("S",Arrays.asList(r,r)).AD(new int[]{10,0}).make()).log10PError(-45).make();if(!new QualByDepth().annotate(null,vc,null).isEmpty())throw new RuntimeException("not empty");System.out.println("SKIP");}else{double q=QualByDepth.fixTooHighQD(Double.parseDouble(s));System.out.printf(Locale.US,"%.2f\\t%016x%n",q,Double.doubleToRawLongBits(q));}}}}
''')
ok(['java','-XX:-UsePerfData','-m','jdk.compiler/com.sun.tools.javac.Main','-proc:none','-cp',J,java])
events=['34.99','35','SKIP','ERROR','45','RESET','35','45','RESET','34.995']
for i in range(10000):
 if i%7==0:events+=['12.25','SKIP']
 if i%11==0:events+=['ERROR']
 events.append(str(35+i%100))
text='\n'.join(events)+'\n';gold=ok(['java','-XX:-UsePerfData','-cp',str(O)+os.pathsep+str(J),'QdStreamProbe'],text).splitlines();actual=ok([EX],text,{'PATH':''}).splitlines();assert len(actual)==len(gold)
bitdiff=[]
for i,(x,y) in enumerate(zip(actual,gold)):
 assert x.split('\t')[0]==y.split('\t')[0],(i,x,y)
 if x!=y:bitdiff.append(dict(index=i,rust=x,java=y))
assert gold[0].startswith('34.99\t') and gold[1].startswith('25.36\t') and gold[4].startswith('28.73\t')
assert actual[1]==actual[6] and actual[4]==actual[7]
# Core-level command adapter: independently infer QUAL/retention for each diagnostic record,
# then share one stream over all emitted sites. It is not a general VCF command.
rs=O/'workflow.rs';rs.write_text('#[path='+json.dumps(str(R/'native-gvcf-oracle/qd_rng.rs'))+'] mod rng;\n#[path='+json.dumps(str(R/'native-gvcf-oracle/retained_call.rs'))+'] mod call;\n'+'''use std::io::{self,BufRead};fn main(){let mut r=rng::QdStream::default();for l in io::stdin().lock().lines(){let l=l.unwrap();let v:Vec<u32>=l.split_whitespace().map(|x|x.parse().unwrap()).collect();let pl=std::array::from_fn(|i|std::array::from_fn(|j|v[1+i*14+j]));let ad=std::array::from_fn(|i|std::array::from_fn(|j|v[1+i*14+10+j]));match call::call(pl,ad).unwrap(){None=>println!("{} SKIP",v[0]),Some(c)=>{assert_eq!(c.keep,vec![0,1,2]);assert!(c.samples.iter().all(|s|s.gt[0]==0&&s.gt[1]>0));let depth:u32=ad.iter().flatten().sum();let raw=c.qual/f64::from(depth);println!("{} {:.2} {:.2}",v[0],c.qual,r.adjust(raw).unwrap());}}}}''')
env=dict(os.environ,CARGO_HOME=str(R/'.cargo'),RUSTUP_HOME=str(R/'.rustup'));ok([R/'.cargo/bin/rustc','--edition=2024',rs,'-o',O/'workflow'],env=env)
base=R/'tests/work/distinct-alt/distinct_alt';native=(base/'original.g.vcf').read_text();header='\n'.join(l for l in native.splitlines() if l.startswith('#'))+'\n';source=next(l for l in rows(base/'original.g.vcf') if l.split('\t')[4]!='<NON_REF>').split('\t')
(O/'ref.fa').write_text('>chr1\n'+'T'*900+'\n');(O/'ref.fa.fai').write_text('chr1\t900\t6\t900\t901\n');(O/'ref.dict').write_text('@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:900\n')
reports=[]
for name,kinds in [('interleaved',['high','ordinary','none','high','high']),('high-only',['high','high','high']),('moved',['ordinary','none','high','ordinary','high','none','high'])]:
 d=O/name;d.mkdir();vcf=header;inputs=[]
 for i,kind in enumerate(kinds):
  f=source.copy();f[1]=str(20+i);ss=[x.split(':') for x in f[9:]];depth=24 if kind=='ordinary' else 4
  for k,s in enumerate(ss):
   s[1]=f'{depth//2},0,{depth//2},0' if k==0 else f'{depth//2},{depth//2},0,0';s[2]=str(depth);s[5]=f'{depth//2},0,{depth//2},0'
   if kind=='none':
    w=[1,0,80,90,100,120];mapping=[0,3,5,1,4,2,3,5,4,5] if k==0 else [0,1,2,3,4,5,3,4,5,5];s[4]=','.join(str(w[j]) for j in mapping);s[3]='1'
  info=dict(t.split('=',1) for t in f[7].split(';'));info['DP']=str(depth*2);info['RAW_MQandDP']=f'{depth*2*3600},{depth*2}';f[7]=';'.join(k+'='+v for k,v in info.items());f[9:]=[':'.join(s) for s in ss];vcf+='\t'.join(f)+'\n';inputs.append(' '.join([f[1]]+[x for s in ss for x in s[4].split(',')+s[1].split(',')]))
 (d/'input.g.vcf').write_text(vcf)
 ok(['java','-XX:-UsePerfData','-Xmx512m','-jar',J,'GenotypeGVCFs','-R',O/'ref.fa','-V',d/'input.g.vcf','-O',d/'original.vcf'])
 actual=ok([O/'workflow'],'\n'.join(inputs)+'\n',{'PATH':''}).splitlines();gold={int(l.split('\t')[1]):l for l in rows(d/'original.vcf')};checked=[]
 for i,line in enumerate(actual):
  v=line.split();pos=int(v[0]);g=gold.get(pos)
  if kinds[i]=='none':assert v[1]=='SKIP' and g is None;checked.append(dict(kind='none',rust=line));continue
  f=g.split('\t');inf=dict(t.split('=',1) for t in f[7].split(';'));assert v[1]==f[5] and v[2]==inf['QD'],(name,i,line,g);checked.append(dict(kind=kinds[i],rust=line,original_row=g))
 reports.append(dict(name=name,checks=checked,input_sha256=hashlib.sha256(vcf.encode()).hexdigest()))
sequence=lambda r:[c['original_row'].split('QD=')[1].split(';')[0] for c in r['checks'] if c['kind']=='high']
assert sequence(reports[0])==sequence(reports[1])==sequence(reports[2]);assert len(set(sequence(reports[0])))==3
# Native integration remains gated: positive and legal-empty results still work;
# high-QD and malformed-low-confidence inputs must not leave output artifacts.
NATIVE=R/'target/debug/examples/native_distinct_joint_dev';guards=[]
def snapshot():return {str(p):p.read_bytes() for p in O.rglob('*') if p.is_file()}
positive=O/'native-positive.vcf';ok([NATIVE,base/'ref.fa',base/'A.g.vcf',base/'B.g.vcf',positive],env={'PATH':''});assert rows(positive)==rows(base/'original.vcf');guards.append('positive complete row unchanged')
before=snapshot();rr=run([NATIVE,base/'ref.fa',base/'A.g.vcf',base/'B.g.vcf',positive],env={'PATH':''});assert rr.returncode==2 and snapshot()==before;guards.append('no overwrite')
empty=R/'tests/work/lowconf-native/q20-20';dest=O/'native-empty.vcf';ok([NATIVE,empty/'ref.fa',empty/'A.g.vcf',empty/'B.g.vcf',dest],env={'PATH':''});assert not rows(dest) and '#CHROM' in dest.read_text();guards.append('legal empty unchanged')
high={}
for sample in ['A','B']:
 ls=[]
 for line in (base/(sample+'.g.vcf')).read_text().splitlines():
  if not line.startswith('#') and line.split('\t')[4]!='<NON_REF>':
   f=line.split('\t');v=f[9].split(':');i=dict(t.split('=',1) for t in f[7].split(';'));v[1]='2,2,0';v[2]='4';v[5]='2,0,2,0';i['DP']='4';i['RAW_MQandDP']='14400,4';f[9]=':'.join(v);f[7]=';'.join(k+'='+v for k,v in i.items());line='\t'.join(f)
  ls.append(line)
 path=O/('high-'+sample+'.g.vcf');path.write_text('\n'.join(ls)+'\n');high[sample]=path
before=snapshot();rr=run([NATIVE,base/'ref.fa',high['A'],high['B'],O/'forbidden.vcf'],env={'PATH':''});assert rr.returncode==2 and 'QD >=35' in rr.stderr and snapshot()==before;guards.append('high QD still refuses without output')
bad=O/'bad.g.vcf';bad.write_text((empty/'B.g.vcf').read_text()+'chr1\tbroken\n');before=snapshot();rr=run([NATIVE,empty/'ref.fa',empty/'A.g.vcf',bad,O/'bad.vcf'],env={'PATH':''});assert rr.returncode==2 and snapshot()==before;guards.append('malformed low confidence refuses without output')
(O/'verification.json').write_text(json.dumps(dict(jar_sha256=PIN,component_events=len(events),high_draws=10004,formatted_all_exact=True,raw_bit_difference_count=len(bitdiff),raw_bit_differences=bitdiff,runtime_guards=guards,initial_java=ok(['java','-XX:-UsePerfData','-cp',str(O)+os.pathsep+str(J),'QdStreamProbe'],'34.99\n35\n45\n').splitlines(),command_reports=reports,scope='isolated stream and independent AF/QD adapter; diagnostic multi-site original command; no native high-QD admission'),indent=2)+'\n');print('component events',len(events),'formatted exact; raw bit differences',len(bitdiff),'; multi-site command streams exact')
