#!/usr/bin/env python3
"""Fresh artificial oracle vs same-session Rust; oracle files never enter generator."""
import argparse,json,pathlib,subprocess,hashlib,shutil
R=pathlib.Path(__file__).resolve().parents[1];p=argparse.ArgumentParser();p.add_argument('--oracle',type=pathlib.Path,required=True);p.add_argument('--out',type=pathlib.Path,required=True);a=p.parse_args();D=a.oracle.resolve();O=a.out.resolve();O.mkdir(parents=True,exist_ok=False);gold=json.loads((D/'results.json').read_text());sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest();assert sha(D/'ref.fa')==gold['reference_sha256']
for c in gold['cases']:
 for path,h in c['source_hashes'].items():assert sha(pathlib.Path(path))==h
rs='#[allow(dead_code)]\n#[path='+json.dumps(str(R/'native-gvcf-oracle/artificial_long_shard.rs'))+'] mod shard;\n'+r'''
fn main()->Result<(),Box<dyn std::error::Error>> {
 let args=std::env::args().skip(1).collect::<Vec<_>>();let input=std::path::Path::new(&args[0]);let out=std::path::Path::new(&args[1]);
 let mut session=gatk_rust::reference_session::Session::open(&input.join("ref.fa"))?;
 for (index,name) in ["artificialA","artificialB"].iter().enumerate(){
 let a=std::fs::read_to_string(input.join(name).join("A.g.vcf"))?;let b=std::fs::read_to_string(input.join(name).join("B.g.vcf"))?;
 for (order,left,right) in [("AB",&a,&b),("BA",&b,&a)] {
 let (merged,final_vcf)=shard::run(&mut session,index,left,right)?;
 gatk_rust::output_pair::write_new_pair((&out.join(format!("{name}-{order}.merged.g.vcf")),merged.as_bytes()),(&out.join(format!("{name}-{order}.final.vcf")),final_vcf.as_bytes()))?;
 }
 for (key,bad) in [("late",format!("{a}broken\n")),("source",a.replace("gatkrs-artificial-long-shard","unknown")),("schema",a.replace("#CHROM","##unknown=x\n#CHROM")),("hole",a.replace("0/0:","./.:"))] {
 let result=shard::run(&mut session,index,&bad,&b).and_then(|(m,f)|{gatk_rust::output_pair::write_new_pair((&out.join(format!("{name}-{key}.g.vcf")),m.as_bytes()),(&out.join(format!("{name}-{key}.vcf")),f.as_bytes()))?;Ok(())});assert!(result.is_err());
 }
 let (m,f)=shard::run(&mut session,index,&a,&b)?;
 assert_eq!(m,std::fs::read_to_string(out.join(format!("{name}-AB.merged.g.vcf")))?);
 assert!(gatk_rust::output_pair::write_new_pair((&out.join(format!("{name}-AB.merged.g.vcf")),m.as_bytes()),(&out.join("must-not-publish.vcf"),f.as_bytes())).is_err());
 assert!(!out.join("must-not-publish.vcf").exists());
 }
 assert_eq!(session.completed_requests(),6);println!("PASS six requests on one audited session");Ok(())
}'''
(O/'main.rs').write_text(rs);(O/'Cargo.toml').write_text('[package]\nname="artificial-long-shard-audit"\nversion="0.0.0"\nedition="2024"\n[workspace]\n[[bin]]\nname="driver"\npath="main.rs"\n[dependencies]\ngatk-rust={path='+json.dumps(str(R))+'}\n')
for command in [['build','--offline'],['clippy','--offline','--locked']]:
 cmd=[str(R/'scripts/cargo-local'),*command,'--manifest-path',str(O/'Cargo.toml')]+(['--','-D','warnings'] if command[0]=='clippy' else []);q=subprocess.run(cmd,capture_output=True,text=True);assert q.returncode==0,q.stdout+q.stderr
q=subprocess.run(list(map(str,[O/'target/debug/driver',D,O])),capture_output=True,text=True,env={'PATH':''});assert q.returncode==0,q.stdout+q.stderr
checks=[]
for c in gold['cases']:
 name=c['contig']+'-'+c['order'];m=O/(name+'.merged.g.vcf');f=O/(name+'.final.vcf');rows=lambda p:[l for l in p.read_text().splitlines() if not l.startswith('#')];assert rows(m)==c['merged_rows'],(rows(m),c['merged_rows']);assert rows(f)==c['final_rows'],(rows(f),c['final_rows']);checks.append({'contig':c['contig'],'position':c['position'],'order':c['order'],'merged_rows':rows(m),'final_rows':rows(f)})
assert len(list(O.glob('*.vcf')))==8
reference_guards=[]
for kind in ['fai','m5','truncated']:
 root=O/('bad-'+kind);root.mkdir();dest=root/'out';dest.mkdir()
 for suffix in ['.fa','.fa.fai','.dict']:shutil.copyfile(D/('ref'+suffix),root/('ref'+suffix))
 if kind=='fai':
  p=root/'ref.fa.fai';ls=p.read_text().splitlines();f=ls[1].split('\t');f[2]=str(int(f[2])+1);ls[1]='\t'.join(f);p.write_text('\n'.join(ls)+'\n')
 elif kind=='m5':
  import re
  p=root/'ref.dict';p.write_text(re.sub(r'M5:[a-f0-9]{32}','M5:'+'0'*32,p.read_text()))
 else:
  p=root/'ref.fa';p.write_bytes(p.read_bytes()[:-3])
 q=subprocess.run(list(map(str,[O/'target/debug/driver',root,dest])),capture_output=True,text=True,env={'PATH':''});assert q.returncode!=0 and not list(dest.iterdir());reference_guards.append({'case':kind,'stderr':q.stderr.strip()})

(O/'results.json').write_text(json.dumps({'checks':checks,'oracle_sha256':sha(D/'results.json'),'same_session_successes':6,'negative_requests':8,'reference_guards':reference_guards,'no_overwrite_guards':2,'scope':'internal artificial contract only, raw headers differ honestly','runtime_PATH':''},indent=2)+'\n');print('PASS 4 complete merge/final pairs, 8 negatives, 2 no-overwrite guards')
