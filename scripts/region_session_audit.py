#!/usr/bin/env python3
"""One Rust process, approved frozen region inputs, no Java/BAM/caller."""
import argparse,json,pathlib,subprocess,hashlib
R=pathlib.Path(__file__).resolve().parents[1];p=argparse.ArgumentParser();p.add_argument('--out',required=True,type=pathlib.Path);a=p.parse_args();O=a.out.resolve();O.mkdir(parents=True,exist_ok=False)
F=R/'tests/work/nonref-likelihoods/balanced24/ref.fa';D=R/'tests/work/core-region-input-v3';inputs=[D/f'extracted{i}.gvcf' for i in range(2)];oracle=json.loads((R/'docs/core-region-input-results.json').read_text());sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
assert sha(F)==oracle['input_hashes'][str(F)]
for i,f in enumerate(inputs):assert sha(f)==oracle['extraction'][i]['sha256']
rs='#[allow(dead_code)]\n#[path='+json.dumps(str(R/'examples/native_combine_gvcfs_dev.rs'))+'] mod native;\n'+r'''
fn main()->Result<(),Box<dyn std::error::Error>> {
 let a:Vec<_>=std::env::args().skip(1).collect();
 let mut session=gatk_rust::reference_session::Session::open(std::path::Path::new(&a[0]))?;
 let sources=[std::fs::read_to_string(&a[1])?,std::fs::read_to_string(&a[2])?];
 let out=std::path::Path::new(&a[3]);
 for (i,order) in [[0,1],[1,0],[1,0],[0,1]].into_iter().enumerate() {
   let text=native::merge_region_session(&mut session,&sources[order[0]],&sources[order[1]])?;
   gatk_rust::output_pair::write_new_file(&out.join(format!("{i}.g.vcf")),text.as_bytes())?;
 }
 let before=session.completed_requests();
 let bad=format!("{}broken\n",sources[0]);
 let attempt=native::merge_region_session(&mut session,&bad,&sources[1]).and_then(|text| {
   gatk_rust::output_pair::write_new_file(&out.join("bad.g.vcf"),text.as_bytes())?; Ok(())
 });
 assert!(attempt.is_err());assert!(!out.join("bad.g.vcf").exists());
 assert_eq!(session.completed_requests(),before);
 // A computation error must not force a valid unchanged session to reopen.
 let text=native::merge_region_session(&mut session,&sources[0],&sources[1])?;
 assert_eq!(text,std::fs::read_to_string(out.join("0.g.vcf"))?);
 assert!(gatk_rust::output_pair::write_new_file(&out.join("0.g.vcf"),b"wrong").is_err());
 println!("{} {}",session.completed_requests(),session.audited_bytes()); Ok(())
}
'''
(O/'main.rs').write_text(rs);(O/'Cargo.toml').write_text('[package]\nname="region-session-audit"\nversion="0.0.0"\nedition="2024"\n[workspace]\n[[bin]]\nname="driver"\npath="main.rs"\n[dependencies]\ngatk-rust={path='+json.dumps(str(R))+'}\n')
q=subprocess.run([str(R/'scripts/cargo-local'),'build','--offline','--manifest-path',str(O/'Cargo.toml')],capture_output=True,text=True);assert q.returncode==0,q.stderr
q=subprocess.run(list(map(str,[O/'target/debug/driver',F,*inputs,O])),env={'PATH':''},capture_output=True,text=True);assert q.returncode==0,q.stdout+q.stderr
assert q.stdout.strip()==f'5 {F.stat().st_size}',q.stdout
checks=[]
for i,order in enumerate(['SR','RS','RS','SR']):
 rows=[l for l in (O/f'{i}.g.vcf').read_text().splitlines() if not l.startswith('#')];assert rows==next(c['merged_rows'] for c in oracle['cases'] if c['order']==order);checks.append({'request':i,'order':order,'merged_rows':rows})
report={'checks':checks,'successful_requests':5,'failed_request_no_output':True,'overwrite_guard':True,'runtime_PATH':'','audit_bytes':F.stat().st_size,'input_sha256':{str(f):sha(f) for f in [F,*inputs]},'scope':'same frozen single-window files, reordered repeated requests; not multiple-site integration or batch CLI'}
(O/'results.json').write_text(json.dumps(report,indent=2)+'\n');print('PASS 4 published complete merges, 1 equal retry, late error no publication, no overwrite')
