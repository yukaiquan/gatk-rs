#!/usr/bin/env python3
"""Independent Rust merge and re-opened final inference; no runtime Java/Python."""
import argparse, hashlib, json, os, pathlib, subprocess
R=pathlib.Path(__file__).resolve().parents[1]
p=argparse.ArgumentParser();p.add_argument('--out',type=pathlib.Path,required=True);p.add_argument('--oracle',type=pathlib.Path,required=True);a=p.parse_args();O=a.out.resolve();O.mkdir(parents=True,exist_ok=False);F=a.oracle.resolve()
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
rs='#![allow(clippy::duplicate_mod)]\n'+''.join('#[allow(dead_code)]\n#[path='+json.dumps(str(R/path))+'] mod '+name+';\n' for name,path in [('merge','native-gvcf-oracle/artificial_annotated_merge.rs'),('artificial','native-gvcf-oracle/artificial_joint.rs'),('joint','native-gvcf-oracle/joint_workflow.rs')])+'''fn main(){let a:Vec<_>=std::env::args().skip(1).collect();let result=(||->Result<(),Box<dyn std::error::Error>>{if a.len()<4{return Err("MODE REF OUT INPUT...".into());}let r=std::fs::read_to_string(&a[1])?;let inputs=a[3..].iter().map(std::fs::read_to_string).collect::<Result<Vec<_>,_>>()?;let out=match a[0].as_str(){"merge"=>merge::merge(&r,&inputs)?,"final" if inputs.len()==1=>artificial::generate_annotated(&r,&inputs[0])?,_=>return Err("mode".into())};if a[0]=="merge" {let dest=std::path::Path::new(&a[2]);for suffix in [".idx",".tbi",".csi"] {let mut side=dest.as_os_str().to_os_string();side.push(suffix);match std::fs::symlink_metadata(&side){Ok(_)=>return Err("existing sidecar".into()),Err(e) if e.kind()==std::io::ErrorKind::NotFound=>(),Err(e)=>return Err(e.into())}}gatk_rust::output_pair::write_new_file(dest,out.as_bytes())?;Ok(())} else {joint::publish(std::path::Path::new(&a[2]),&out)}})();if let Err(e)=result{eprintln!("{e}");std::process::exit(2);}}'''
(O/'driver.rs').write_text(rs);(O/'Cargo.toml').write_text('[package]\nname="cohort-annotation-audit"\nversion="0.0.0"\nedition="2024"\n[workspace]\n[[bin]]\nname="driver"\npath="driver.rs"\n[dependencies]\ngatk-rust={path='+json.dumps(str(R))+'}\n')
env=dict(os.environ,CARGO_HOME=str(R/'.cargo'),RUSTUP_HOME=str(R/'.rustup'))
for cmd in [['build','--offline'],['test','--offline','--locked'],['clippy','--offline','--locked']]:
 q=subprocess.run([str(R/'scripts/cargo-local'),*cmd,'--manifest-path',str(O/'Cargo.toml'),*(['--','-D','warnings'] if cmd[0]=='clippy' else [])],env=env,text=True,capture_output=True);assert q.returncode==0,q.stderr
D=O/'target/debug/driver';ref=F/'toy.fa'
def run(mode,inputs,out,reference=ref):return subprocess.run(list(map(str,[D,mode,reference,out,*inputs])),text=True,capture_output=True,env={'PATH':''},timeout=30)
def rows(p):return [l for l in p.read_text().splitlines() if not l.startswith('#')]
checks=[];guards=[]
for c in json.loads((F/'results.json').read_text())['cases']:
 d=F/f"n{c['samples']}-k{c['contributors']}";inputs=sorted(d.glob('S*.g.vcf'))
 assert {x.name:sha(x) for x in inputs}==c['input_hashes']
 if c['order']=='reverse':inputs.reverse()
 stem=f"n{c['samples']}-k{c['contributors']}-{c['order']}";m=O/(stem+'.merged.g.vcf')
 q=run('merge',inputs,m);assert q.returncode==0,q.stderr
 assert rows(m)==c['merged_rows'],(rows(m),c['merged_rows'])
 finals=[]
 for origin,source in [('original',d/(c['order']+'.merged.g.vcf')),('rust',m)]:
  out=O/(stem+'.'+origin+'.vcf');q=run('final',[source],out);assert q.returncode==0,q.stderr
  assert rows(out)==c['final_rows'],(rows(out),c['final_rows']);finals.append(dict(origin=origin,rows=rows(out)))
 checks.append(dict(samples=c['samples'],contributors=c['contributors'],order=c['order'],merged_rows=rows(m),finals=finals))
# Every invalid input is sent to the actual private executable, and must leave
# neither a result nor a temporary sibling. No exception fallback is allowed.
inputs=sorted((F/'n6-k3').glob('S*.g.vcf'));source=inputs[-1].read_text()
def refuse(label,mode,paths):
 out=O/(label+'.out.vcf');before=set(O.iterdir());q=run(mode,paths,out)
 assert q.returncode!=0 and not out.exists() and set(O.iterdir())==before,(label,q.stderr)
 guards.append(dict(case=label,error=q.stderr.strip()))
for label,mut in [('unknown-source',lambda s:s.replace('gatkrs-artificial-cohort-diagnostic','unknown')),
 ('late-damage',lambda s:s+'bad\n'),
 ('missing-last-block',lambda s:'\n'.join(s.splitlines()[:-1])+'\n'),
 ('gap',lambda s:s.replace('toy\t1\t.','toy\t2\t.')),
 ('reversed-END',lambda s:s.replace('END=100','END=1')),
 ('overflow-END',lambda s:s.replace('END=100','END=18446744073709551616')),('late-pl-width',lambda s:s.rsplit(':',1)[0]+':0,60\n'),
 ('wrong-ref',lambda s:s.replace('toy\t1\t.\tA','toy\t1\t.\tT'))]:
 x=O/(label+'.g.vcf');x.write_text(mut(source));refuse(label,'merge',[*inputs[:-1],x])
refuse('duplicate-sample','merge',[*inputs[:-1],inputs[0]])
refuse('sample-limit','merge',inputs[:5])
m=O/'n6-k3-forward.merged.g.vcf';text=m.read_text()
def change_block(s,drop=False):
 lines=s.splitlines()
 for i,line in enumerate(lines):
  if line.startswith('#'):continue
  f=line.split('\t')
  if f[4]=='<NON_REF>' and f[1]!='1':
   if drop:del lines[i]
   else:f[3]='T' if f[3]!='T' else 'A';lines[i]='\t'.join(f)
   return '\n'.join(lines)+'\n'
 raise AssertionError('no reference block')
for label,mut in [('split-block-REF',change_block),('missing-merged-block',lambda s:change_block(s,True)),('missing-SB',lambda s:s.replace(':8,2,3,7',':.')),
 ('missing-MQ',lambda s:s.replace('RAW_MQandDP=165000,66;','')),
 ('bad-SB',lambda s:s.replace(':8,2,3,7',':8,2,3,8')),
 ('bad-AD-SB',lambda s:s.replace(':8,2,3,7',':7,2,4,7')),
 ('MQ-depth',lambda s:s.replace('165000,66','165000,65')),
 ('mixed-source',lambda s:s.replace('##source=gatkrs-artificial-merge-internal','##source=CombineGVCFs')),
 ('bad-final-tail',lambda s:s+'bad\n')]:
 x=O/(label+'.g.vcf');x.write_text(mut(text));refuse(label,'final',[x])
for mode,paths in [('merge',inputs),('final',[m])]:
 out=O/(mode+'.existing.vcf');out.write_text('sentinel');q=run(mode,paths,out);assert q.returncode!=0 and out.read_text()=='sentinel';guards.append(dict(case=mode+'-existing',error=q.stderr.strip()))
for n,k in [(6,3),(12,6)]:
 d=F/f'n{n}-k{k}'
 for tool,extra in [('CombineGVCFs',sum([['-V',str(x)] for x in sorted(d.glob('S*.g.vcf'))],[])),('GenotypeGVCFs',['-V',str(d/'forward.merged.g.vcf')])]:
  out=O/f'public-{tool}-{n}.vcf'
  cmd=[str(R/'target/debug/gatkrs'),tool,'--rust-experimental','true','--rust-cohort-size',str(n),'-R',str(ref),*extra,'-O',str(out),'--create-output-variant-index','false']
  q=subprocess.run(cmd,capture_output=True,text=True,env={'PATH':''},timeout=30)
  assert q.returncode!=0 and not out.exists()
  guards.append(dict(case=f'public-{tool}-{n}-closed',error=q.stderr.strip()))
report=dict(scope='Internal artificial positive-depth 6/12 single-SNP merge and independent final; no native CLI admission',checks=checks,guards=guards,source_hashes={str(p.relative_to(R)):sha(p) for p in [R/'native-gvcf-oracle/artificial_joint.rs',R/'native-gvcf-oracle/artificial_annotated_merge.rs',R/'src/bounded_annotations.rs',R/'native-gvcf-oracle/block_partition.rs']})
(O/'results.json').write_text(json.dumps(report,indent=2)+'\n');print('PASS',len(checks),'merges',sum(len(x['finals']) for x in checks),'independent finals',len(guards),'guards')
