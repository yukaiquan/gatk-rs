#!/usr/bin/env python3
"""Approved positive-depth region files only; no Java, BAM or Caller."""
import argparse, hashlib, json, pathlib, shutil, subprocess
R=pathlib.Path(__file__).resolve().parents[1]
p=argparse.ArgumentParser();p.add_argument('--out',required=True);O=pathlib.Path(p.parse_args().out).resolve();O.mkdir(parents=True,exist_ok=False)
F=R/'tests/work/nonref-likelihoods/balanced24/ref.fa'
D=R/'tests/work/core-region-input-v3';sources=[D/f'extracted{i}.gvcf' for i in range(2)]
expected=json.loads((R/'docs/core-region-input-results.json').read_text())
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
assert sha(F)==expected['input_hashes'][str(F)]
for i,s in enumerate(sources):
 assert sha(s)==expected['extraction'][i]['sha256']
 for l in s.read_text().splitlines():
  if l.startswith('#'):continue
  f=l.split('\t');fmt=f[8].split(':')
  for sample in f[9:]:
   v=dict(zip(fmt,sample.split(':')))
   assert 'DP' in v and int(v['DP'])>0, 'outside positive-depth audit contract'
for src,name in [(F,'ref.fa'),(pathlib.Path(str(F)+'.fai'),'ref.fa.fai'),(F.with_suffix('.dict'),'ref.dict')]:shutil.copyfile(src,O/name)
mods=''
for name,path in [('native','examples/native_combine_gvcfs_dev.rs'),('joint','native-gvcf-oracle/joint_workflow.rs'),('input','native-gvcf-oracle/merged_input.rs'),('chain','native-gvcf-oracle/region_chain.rs')]:
 mods+='#[allow(dead_code, unused_imports)]\n#[path='+json.dumps(str(R/path))+'] mod '+name+';\n'
(O/'main.rs').write_text(mods+'use native::{block, schema};\n'+r'''
fn main()->Result<(),Box<dyn std::error::Error>> {
 let args=std::env::args().skip(1).collect::<Vec<_>>();let out=std::path::Path::new(&args[0]);
 let sources=[std::fs::read_to_string(&args[1])?,std::fs::read_to_string(&args[2])?];
 let before=gatk_rust::reference_session::thread_audit_runs();
 let mut context=chain::Context::open(&out.join("ref.fa"))?;
 for (label,order) in [("SR",[0,1]),("RS",[1,0])] {
  let merged=out.join(format!("{label}.g.vcf"));let final_path=out.join(format!("{label}.vcf"));
  context.combine(&sources[order[0]],&sources[order[1]],&merged)?;
  context.genotype(&merged,&final_path)?;
  let old=std::fs::read(&merged)?;assert!(context.combine(&sources[order[0]],&sources[order[1]],&merged).is_err());assert_eq!(old,std::fs::read(&merged)?);
  let old=std::fs::read(&final_path)?;assert!(context.genotype(&merged,&final_path).is_err());assert_eq!(old,std::fs::read(&final_path)?);
 }
 let completed=context.completed_requests();
 let bad=out.join("late.g.vcf");std::fs::write(&bad,format!("{}broken\n",std::fs::read_to_string(out.join("SR.g.vcf"))?))?;
 assert!(context.genotype(&bad,&out.join("bad-final.vcf")).is_err());assert!(!out.join("bad-final.vcf").exists());
 assert!(context.combine(&format!("{}broken\n",sources[0]),&sources[1],&out.join("bad-merge.g.vcf")).is_err());assert!(!out.join("bad-merge.g.vcf").exists());
 assert_eq!(context.completed_requests(),completed);
 std::fs::remove_file(out.join("ref.fa.fai"))?;
 assert!(context.genotype(&out.join("SR.g.vcf"),&out.join("changed.vcf")).is_err());assert!(!out.join("changed.vcf").exists());
 assert_eq!(context.completed_requests(),completed);
 assert_eq!(gatk_rust::reference_session::thread_audit_runs()-before,1);
 println!("audit_runs=1 completed={} bytes={}",completed,context.audited_bytes());Ok(())
}
''')
(O/'Cargo.toml').write_text('[package]\nname="region-chain-session-audit"\nversion="0.0.0"\nedition="2024"\n[workspace]\n[[bin]]\nname="driver"\npath="main.rs"\n[dependencies]\ngatk-rust={path='+json.dumps(str(R))+'}\n')
for task in ['build','clippy']:
 cmd=[str(R/'scripts/cargo-local'),task,'--offline','--manifest-path',str(O/'Cargo.toml')]
 if task=='clippy':cmd+=['--','-D','warnings']
 q=subprocess.run(cmd,capture_output=True,text=True);assert q.returncode==0,q.stderr
q=subprocess.run([str(O/'target/debug/driver'),str(O),*map(str,sources)],cwd='/tmp',env={'PATH':''},text=True,capture_output=True)
assert q.returncode==0,q.stdout+q.stderr
assert q.stdout.strip()==f'audit_runs=1 completed=8 bytes={F.stat().st_size}',q.stdout
checks=[]
for order in ['SR','RS']:
 e=next(c for c in expected['cases'] if c['order']==order)
 for name,key in [(order+'.g.vcf','merged_rows'),(order+'.vcf','final_rows')]:
  rows=[l for l in (O/name).read_text().splitlines() if not l.startswith('#')]
  assert rows==e[key],(name,rows,e[key]);checks.append(dict(file=name,rows=rows))
report=dict(checks=checks,actual_audit_runs=1,audit_bytes=F.stat().st_size,completed_computations=8,guards=7,runtime_PATH='',inputs={str(s):sha(s) for s in [F,*sources]},scope='two orders of one frozen region fixture; file reread; public CLI unchanged; completed counts include computation before no-clobber publication failure')
(O/'results.json').write_text(json.dumps(report,indent=2)+'\n');print('PASS 2 complete merges + 2 reopened-file finals, 1 actual audit, 7 guards')
