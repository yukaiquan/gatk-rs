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
 let a:Vec<_>=std::env::args().skip(1).collect();let out=std::path::Path::new(&a[0]);
 let first=std::path::Path::new(&a[1]);let second=std::path::Path::new(&a[2]);
 let broken=out.join("broken.gvcf");std::fs::write(&broken,format!("{}broken\n",std::fs::read_to_string(first)?))?;
 let dirs:Vec<_>=(0..6).map(|i|out.join(format!("request-{i}"))).collect();std::fs::create_dir(&dirs[4])?;std::fs::write(dirs[4].join("sentinel"),b"keep")?;
 let before=gatk_rust::reference_session::thread_audit_runs();
 let mut context=chain::Context::open(&out.join("ref.fa"))?;
 let requests:Vec<_>=(0..6).map(|i|chain::Request {
  first: if i==2 { &broken } else if i%2==0 {first} else {second},
  second: if i%2==0 {second} else {first},destination:&dirs[i]
 }).collect();
 let results=context.batch(&requests)?;assert_eq!(results.iter().map(Result::is_ok).collect::<Vec<_>>(),vec![true,true,false,true,false,true]);
 assert!(!dirs[2].exists());assert_eq!(std::fs::read(dirs[4].join("sentinel"))?,b"keep");
 let many:Vec<_>=(0..32).map(|i|out.join(format!("repeat-{i}"))).collect();
 let requests:Vec<_>=many.iter().enumerate().map(|(i,destination)|chain::Request {first:if i%2==0{first}else{second},second:if i%2==0{second}else{first},destination}).collect();
 assert!(context.batch(&requests)?.iter().all(Result::is_ok));
 let before_reject=context.completed_requests();
 let over:Vec<_>=(0..33).map(|_|chain::Request{first,second,destination:&out.join("unused")}).collect();
 assert!(context.batch(&over).is_err());assert!(context.batch(&[]).is_err());
 assert_eq!(context.completed_requests(),before_reject);
 assert_eq!(context.completed_requests(),72); // 36 successful two-stage requests.
 assert_eq!(gatk_rust::reference_session::thread_audit_runs()-before,1);
 assert!(!std::fs::read_dir(out)?.any(|e|e.unwrap().file_name().to_string_lossy().starts_with(".gatk-region-batch-")));
 println!("requests=38 success=36 failed=2 audits=1 computations=72 bytes={}",context.audited_bytes());Ok(())
}
'''.replace('let over:Vec<_>=','let unused=out.join("unused");let over:Vec<_>=').replace('destination:&out.join("unused")','destination:&unused'))
(O/'Cargo.toml').write_text('[package]\nname="region-batch-audit"\nversion="0.0.0"\nedition="2024"\n[workspace]\n[[bin]]\nname="driver"\npath="main.rs"\n[dependencies]\ngatk-rust={path='+json.dumps(str(R))+'}\n')
for task in ['build','clippy']:
 cmd=[str(R/'scripts/cargo-local'),task,'--offline','--manifest-path',str(O/'Cargo.toml')]
 if task=='clippy':cmd+=['--','-D','warnings']
 q=subprocess.run(cmd,capture_output=True,text=True);assert q.returncode==0,q.stderr
q=subprocess.run([str(O/'target/debug/driver'),str(O),*map(str,sources)],cwd='/tmp',env={'PATH':''},capture_output=True,text=True);assert q.returncode==0,q.stdout+q.stderr
assert q.stdout.strip()==f'requests=38 success=36 failed=2 audits=1 computations=72 bytes={F.stat().st_size}',q.stdout
checks=[]
for name,order in [(f'request-{i}','SR' if i%2==0 else 'RS') for i in [0,1,3,5]]+[(f'repeat-{i}','SR' if i%2==0 else 'RS') for i in range(32)]:
 e=next(c for c in expected['cases'] if c['order']==order);d=O/name
 assert sorted(p.name for p in d.iterdir())==['final.vcf','merged.g.vcf']
 for filename,key in [('merged.g.vcf','merged_rows'),('final.vcf','final_rows')]:
  got=[l for l in (d/filename).read_text().splitlines() if not l.startswith('#')];assert got==e[key],name
 checks.append(dict(request=name,order=order,merged_sha256=sha(d/'merged.g.vcf'),final_sha256=sha(d/'final.vcf')))
report=dict(checks=checks,actual_full_audits=1,requests=38,success=36,failed=2,audited_bytes=F.stat().st_size,guards=['late malformed source isolated','existing directory preserved','later requests succeed','empty and 33-request batches rejected','no staging residue'],runtime_PATH='',scope='repetitions/orders of one approved single-SNP fixture, not multi-site integration')
(O/'results.json').write_text(json.dumps(report,indent=2)+'\n');print('PASS 36 complete two-stage results / 38 ordered requests; actual audits=1')
