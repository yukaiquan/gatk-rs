#!/usr/bin/env python3
"""Frozen native annotation evidence only; no BAM or Java execution."""
import argparse,hashlib,json,pathlib,subprocess,shutil
R=pathlib.Path(__file__).resolve().parents[1];p=argparse.ArgumentParser();p.add_argument('--out',type=pathlib.Path,required=True);a=p.parse_args();O=a.out.resolve();O.mkdir(parents=True,exist_ok=False)
D=R/'tests/work/native-strands';baseline=json.loads((D/'verification.json').read_text());sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest();rows=lambda p:[l for l in p.read_text().splitlines() if not l.startswith('#')]
modules=''
for name,file in [('block','block.rs'),('schema','schema.rs'),('joint','joint_workflow.rs'),('input','merged_input.rs')]:modules+='#[allow(dead_code)]\n#[path='+json.dumps(str(R/'native-gvcf-oracle'/file))+'] mod '+name+';\n'
rs=modules+r'''
fn main()->Result<(),Box<dyn std::error::Error>> {
 let a=std::env::args().skip(1).collect::<Vec<_>>();if a.len()<4 || (a.len()-1)%3!=0{return Err("reference and mode/input/output triples".into());}
 let mut session=gatk_rust::reference_session::Session::open(std::path::Path::new(&a[0]))?;
 for v in a[1..].chunks(3) {
  let source=match v[0].as_str(){"original"=>input::Producer::Original,"rust"=>input::Producer::Rust,_=>return Err("mode".into())};
  let text=gatk_rust::diagnostic_gvcf_input::read(std::path::Path::new(&v[1]),false)?;
  let result=input::genotype_session(&mut session,&text,source,false)?;
  session.check_unchanged()?;gatk_rust::output_pair::write_new_file(std::path::Path::new(&v[2]),result.as_bytes())?;
 }
 assert_eq!(session.completed_requests() as usize,(a.len()-1)/3);println!("requests={} audited_bytes={}",session.completed_requests(),session.audited_bytes());Ok(())}
'''
(O/'main.rs').write_text(rs);(O/'Cargo.toml').write_text('[package]\nname="native-session-audit"\nversion="0.0.0"\nedition="2024"\n[workspace]\n[[bin]]\nname="driver"\npath="main.rs"\n[dependencies]\ngatk-rust={path='+json.dumps(str(R))+'}\n')
for c in [['build','--offline'],['clippy','--offline','--locked']]:
 q=subprocess.run([str(R/'scripts/cargo-local'),*c,'--manifest-path',str(O/'Cargo.toml')]+(['--','-D','warnings'] if c[0]=='clippy' else []),capture_output=True,text=True);assert q.returncode==0,q.stderr
B=O/'target/debug/driver';G=R/'target/debug/gatkrs';checks=[];guards=[]
def run(c):return subprocess.run(list(map(str,c)),cwd='/tmp',env={'PATH':''},capture_output=True,text=True)
def cli(ref,src,dest,indexed):return [G,'GenotypeGVCFs','--rust-experimental','true','-R',ref,'-V',src,'-O',dest,'--create-output-variant-index','false']+(['--rust-indexed-reference','true'] if indexed else [])
for c in baseline['cases']:
 name=c['case'];d=D/name
 # Never open BAM files; their hashes remain historical metadata only.
 for f,h in c['input_hashes'].items():
  if f.endswith(('.fa','.vcf')):assert sha(d/f)==h,(name,f)
 expected=rows(d/'original.vcf');command=[B,d/'ref.fa'];destinations=[]
 for mode,file in [('original','original.g.vcf'),('rust','rust.g.vcf'),('rust','reverse.g.vcf')]:
  src=d/file;out=O/(name+'-'+file+'.vcf');command.extend([mode,src,out]);destinations.append((mode,src,out))
 q=run(command);assert q.returncode==0,(name,q.stderr)
 for mode,src,out in destinations:
  file=src.name
  assert rows(out)==expected,(name,mode,rows(out),expected)
  f=expected[0].split('\t');info=dict(x.split('=',1) for x in f[7].split(';'))
  assert {'FS','SOR','MQ','QD','BaseQRankSum','MQRankSum','ReadPosRankSum','ExcessHet'}<=info.keys()
  checks.append({'case':name,'producer':mode,'source':src.name,'sha256':sha(src),'complete_final_rows':expected,'session':q.stdout.strip()})
  target=O/(name+'-'+file+'-plain-cli.vcf');z=run(cli(d/'ref.fa',src,target,False));assert z.returncode==0,z.stderr;assert rows(target)==expected
  target=O/(name+'-'+file+'-indexed-cli.vcf');z=run(cli(d/'ref.fa',src,target,True))
  if mode=='original':assert z.returncode==0,z.stderr;assert rows(target)==expected
  else:assert z.returncode!=0 and not target.exists();guards.append(name+'-'+file+'-unchanged-indexed-rust-contract')
  before=out.read_bytes();z=run([B,d/'ref.fa',mode,src,out]);assert z.returncode!=0 and out.read_bytes()==before;guards.append(name+'-'+file+'-no-overwrite')
source=D/'mixed/original.g.vcf';text=source.read_text();ls=text.splitlines();i=next(i for i,l in enumerate(ls) if not l.startswith('#') and ',<NON_REF>' in l)
def edit(field,value):
 lines=ls.copy();f=lines[i].split('\t');f[field]=value(f[field]);lines[i]='\t'.join(f);return '\n'.join(lines)+'\n'
mutations={'late':text+'bad\n','unknown-schema':text.replace('#CHROM','##unknown=x\n#CHROM'),'bad-ref':edit(3,lambda x:'A' if x!='A' else 'C'),'bad-mq':edit(7,lambda x:x.replace('RAW_MQandDP=86400,24','RAW_MQandDP=NaN,24')),'bad-ranksum':edit(7,lambda x:x.replace('BaseQRankSum=0.00','BaseQRankSum=NaN')),'missing-sb':edit(8,lambda x:x.replace(':SB',''))}
for name,t in mutations.items():
 assert t!=text,name
 src=O/(name+'.g.vcf');src.write_text(t);dest=O/(name+'.vcf');q=run([B,D/'mixed/ref.fa','original',src,dest]);assert q.returncode!=0 and not dest.exists(),(name,q.stderr);guards.append({'case':name,'error':q.stderr.strip()})
for kind in ['m5','fai']:
 d=O/kind;d.mkdir()
 for f in ['ref.fa','ref.fa.fai','ref.dict']:shutil.copyfile(D/'mixed'/f,d/f)
 if kind=='m5':
  import re
  p=d/'ref.dict';p.write_text(re.sub(r'M5:[a-f0-9]{32}','M5:'+'0'*32,p.read_text()))
 else:
  p=d/'ref.fa.fai';f=p.read_text().strip().split('\t');f[2]=str(int(f[2])+1);p.write_text('\t'.join(f)+'\n')
 dest=d/'new.vcf';q=run([B,d/'ref.fa','original',source,dest]);assert q.returncode!=0 and not dest.exists();guards.append(kind)
(O/'results.json').write_text(json.dumps({'checks':checks,'guards':guards,'runtime_PATH':'','baseline_sha256':sha(D/'verification.json'),'scope':'native short reference, unchanged source/schema, session reference checks + existing annotation kernel; no long-coordinate producer evidence'},indent=2)+'\n');print('PASS',len(checks),'session whole-row comparisons;',len(checks)+5,'CLI whole-row comparisons;',len(guards),'guards')
