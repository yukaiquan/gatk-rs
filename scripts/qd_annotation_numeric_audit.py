#!/usr/bin/env python3
"""Positive-depth annotation-only probes. No files with sequence/read/site records."""
import argparse, hashlib, json, pathlib, subprocess
p=argparse.ArgumentParser();p.add_argument('--out',required=True);a=p.parse_args()
r=pathlib.Path(__file__).resolve().parents[1];o=pathlib.Path(a.out).resolve();o.mkdir(parents=True,exist_ok=False)
j=r/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar'
pin=json.loads((r/'docs/upstream-lock.json').read_text())['local_jar_sha256'];assert hashlib.file_digest(j.open('rb'),'sha256').hexdigest()==pin
cases=['100 0/1 9 1 0/1 8 2','100 0/1 9 1 0/1 9 1','349.9 0/1 9 1 0/0 10 1','349.95 0/1 9 1 0/0 10 1','350 0/1 9 1 0/0 10 1','100 0/1 9 1 0/1 8 2','450 0/1 9 1 0/0 10 1','700 1/1 0 10 0/1 8 2']
java=o/'PositiveQd.java';java.write_text('''import java.util.*;import htsjdk.variant.variantcontext.*;import org.broadinstitute.hellbender.utils.Utils;import org.broadinstitute.hellbender.tools.walkers.annotator.QualByDepth;
class PositiveQd { public static void main(String[] args){
 Locale.setDefault(Locale.US); Utils.resetRandomGenerator(); Scanner in=new Scanner(System.in);
 while(in.hasNextLine()) {String[] s=in.nextLine().split(" ");double q=Double.parseDouble(s[0]);
 Allele ref=Allele.create("A",true),alt=Allele.create("T",false);var gs=new ArrayList<Genotype>();
 for(int i=0;i<2;i++){int n=1+i*3;String[] gt=s[n].split("/");gs.add(new GenotypeBuilder("S"+i,Arrays.asList(gt[0].equals("0")?ref:alt,gt[1].equals("0")?ref:alt)).AD(new int[]{Integer.parseInt(s[n+1]),Integer.parseInt(s[n+2])}).make());}
 var vc=new VariantContextBuilder("numeric", "coordinate",1,1,Arrays.asList(ref,alt)).genotypes(gs).log10PError(-q/10).make();
 System.out.println(new QualByDepth().annotate(null,vc,null).get("QD"));
 }}}
''')
rs=o/'probe.rs';rs.write_text(''.join('#[allow(dead_code)]\n#[path='+json.dumps(str(r/'native-gvcf-oracle'/f'{m}.rs'))+'] mod '+m+';\n' for m in ['depth_annotations','qd_rng','qd_annotation'])+'''use std::io::{self,BufRead};
fn main(){let mut state=qd_rng::QdStream::default();for l in io::stdin().lock().lines(){let l=l.unwrap();let v:Vec<_>=l.split_whitespace().collect();let s=std::array::from_fn(|i|{let n=1+3*i;depth_annotations::Sample{gt:v[n],ad:[v[n+1].parse().unwrap(),v[n+2].parse().unwrap()]}});let result=qd_annotation::annotate(v[0].parse().unwrap(),&s,&mut state).unwrap();println!("{} {}",result,state.gaussian_draws);}}
''')
rustc=next((r/'.rustup/toolchains').glob('*/bin/rustc'))
def run(cmd,**kw):
 v=subprocess.run(list(map(str,cmd)),capture_output=True,text=True,timeout=120,**kw);assert v.returncode==0,(cmd,v.stderr);return v.stdout
run([rustc,'--edition=2024',rs,'-o',o/'probe'])
run([rustc,'--edition=2024','--test',rs,'-o',o/'unit'])
unit=run([o/'unit']);results=[]
for repeat in range(2):
 text='\n'.join(cases)+'\n';gold=run(['java','-XX:-UsePerfData','--class-path',j,java],input=text).splitlines();actual=run([o/'probe'],input=text,env={'PATH':''}).splitlines()
 assert [v.split()[0] for v in actual]==gold,(actual,gold)
 draws=[int(v.split()[1]) for v in actual];assert draws==[0,0,0,0,1,1,2,3],draws
 results.append(dict(original=gold,rust=actual))
assert results[0]==results[1]
report=dict(scope='numeric positive-depth QD annotation, same nominal coordinate per independent input, no merged-file/CLI claim',jar_sha256=pin,cases=cases,runs=results,unit_output=unit,source_sha256={m:hashlib.sha256((r/'native-gvcf-oracle'/f'{m}.rs').read_bytes()).hexdigest() for m in ['depth_annotations','qd_rng','qd_annotation']})
(o/'results.json').write_text(json.dumps(report,indent=2)+'\n');print('8 numeric cases x 2 resets exact; draw counts exact; unit tests passed')
