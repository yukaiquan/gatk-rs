#!/usr/bin/env python3
"""Independent Rust merge and re-opened final inference; no runtime Java/Python."""
import argparse, hashlib, json, os, pathlib, subprocess
R=pathlib.Path(__file__).resolve().parents[1]
p=argparse.ArgumentParser();p.add_argument('--out',type=pathlib.Path,required=True);p.add_argument('--oracle',type=pathlib.Path,required=True);p.add_argument('--expect-refusal',action='store_true');a=p.parse_args();O=a.out.resolve();O.mkdir(parents=True,exist_ok=False);F=a.oracle.resolve()
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
rs='#![allow(clippy::duplicate_mod)]\n'+''.join('#[allow(dead_code)]\n#[path='+json.dumps(str(R/path))+'] mod '+name+';\n' for name,path in [('merge','native-gvcf-oracle/artificial_annotated_merge.rs'),('artificial','native-gvcf-oracle/artificial_joint.rs'),('joint','native-gvcf-oracle/joint_workflow.rs')])+'''fn main(){let a:Vec<_>=std::env::args().skip(1).collect();let result=(||->Result<(),Box<dyn std::error::Error>>{if a.len()<4{return Err("MODE REF OUT INPUT...".into());}let r=std::fs::read_to_string(&a[1])?;let inputs=a[3..].iter().map(std::fs::read_to_string).collect::<Result<Vec<_>,_>>()?;let out=match a[0].as_str(){"merge"=>merge::merge(&r,&inputs)?,"final" if inputs.len()==1=>artificial::generate_annotated(&r,&inputs[0])?,_=>return Err("mode".into())};if a[0]=="merge" {let dest=std::path::Path::new(&a[2]);for suffix in [".idx",".tbi",".csi"] {let mut side=dest.as_os_str().to_os_string();side.push(suffix);match std::fs::symlink_metadata(&side){Ok(_)=>return Err("existing sidecar".into()),Err(e) if e.kind()==std::io::ErrorKind::NotFound=>(),Err(e)=>return Err(e.into())}}gatk_rust::output_pair::write_new_file(dest,out.as_bytes())?;Ok(())} else {joint::publish(std::path::Path::new(&a[2]),&out)}})();if let Err(e)=result{eprintln!("{e}");std::process::exit(2);}}'''
(O/'driver.rs').write_text(rs);(O/'Cargo.toml').write_text('[package]\nname="cohort-annotation-audit"\nversion="0.0.0"\nedition="2024"\n[workspace]\n[[bin]]\nname="driver"\npath="driver.rs"\n[dependencies]\ngatk-rust={path='+json.dumps(str(R))+'}\n')
env=dict(os.environ,CARGO_HOME=str(R/'.cargo'),RUSTUP_HOME=str(R/'.rustup'))
q=subprocess.run([str(R/'scripts/cargo-local'),'build','--offline','--manifest-path',str(O/'Cargo.toml')],env=env,text=True,capture_output=True);assert q.returncode==0,q.stderr
D=O/'target/debug/driver';ref=F/'toy.fa'
def run(mode,inputs,out):return subprocess.run(list(map(str,[D,mode,ref,out,*inputs])),text=True,capture_output=True,env={'PATH':''},timeout=30)
def rows(p):return [l for l in p.read_text().splitlines() if not l.startswith('#')]
checks=[];guards=[]
for c in json.loads((F/'results.json').read_text())['cases']:
 d=F/f"n{c['samples']}-k{c['contributors']}";inputs=sorted(d.glob('S*.g.vcf'))
 assert {x.name:sha(x) for x in inputs}==c['input_hashes']
 if c['order']=='reverse':inputs.reverse()
 stem=f"n{c['samples']}-k{c['contributors']}-{c['order']}";m=O/(stem+'.merged.g.vcf');q=run('merge',inputs,m);assert q.returncode==0,q.stderr
 assert rows(m)==c['merged_rows'],(rows(m),c['merged_rows'])
 finals=[]
 for origin,source in [('original',d/(c['order']+'.merged.g.vcf')),('rust',m)]:
  out=O/(stem+'.'+origin+'.vcf');q=run('final',[source],out)
  if a.expect_refusal:
   assert q.returncode!=0 and 'high QD' in q.stderr and not out.exists(),q.stderr
   finals.append(dict(origin=origin,error=q.stderr.strip()));continue
  assert q.returncode==0,q.stderr
  assert rows(out)==c['final_rows'],(rows(out),c['final_rows'])
  assert next(l for l in out.read_text().splitlines() if l.startswith('#CHROM')).split('\t')[9:]==next(l for l in source.read_text().splitlines() if l.startswith('#CHROM')).split('\t')[9:]
  finals.append(dict(origin=origin,rows=rows(out)))
  before=out.read_bytes();q=run('final',[source],out);assert q.returncode!=0 and out.read_bytes()==before;guards.append('no-overwrite-'+stem+origin)
 checks.append(dict(samples=c['samples'],order=c['order'],merged_rows=rows(m),finals=finals))
# Positive-depth single-site negative cases: no zero-depth or extra site fixtures.
source=O/'n6-k3-forward.merged.g.vcf';text=source.read_text()
for label,value in [('late-damage',text+'bad\n'),('source',text.replace('gatkrs-artificial-merge-internal','unknown')),('missing-SB',text.replace('GT:AD:DP:GQ:MIN_DP:PL:SB','GT:AD:DP:GQ:MIN_DP:PL:UNKNOWN'))]:
 path=O/(label+'.g.vcf');path.write_text(value);dest=O/(label+'.vcf');before=set(O.iterdir());q=run('final',[path],dest);assert q.returncode!=0 and set(O.iterdir())==before,(label,q.stderr);guards.append(dict(case=label,error=q.stderr.strip()))
(O/'results.json').write_text(json.dumps(dict(checks=checks,guards=guards,expected_refusal=a.expect_refusal),indent=2)+'\n')
print('PASS',len(checks),'merges',sum(len(c['finals']) for c in checks),'final checks',len(guards),'guards')
