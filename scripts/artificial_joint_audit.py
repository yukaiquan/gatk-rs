#!/usr/bin/env python3
"""Actual Rust final-row generation from approved artificial merged files; no Java."""
import argparse,hashlib,json,os,pathlib,subprocess
R=pathlib.Path(__file__).resolve().parents[1];p=argparse.ArgumentParser();p.add_argument('--out',type=pathlib.Path,required=True);a=p.parse_args();O=a.out.resolve();O.mkdir(parents=True,exist_ok=False)
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest();frozen=json.loads((R/'docs/cohort-scale-diagnostic-results.json').read_text());F=R/'tests/work/cohort-scale-verified/toy.fa'
# Only the harness has access to frozen expectations. The Rust function receives
# reference and merged TEXT, and cannot read an oracle or any other file.
# The publisher and generator intentionally reuse two existing modules; the
# scratch harness compiles them twice, without duplicating their source logic.
rs='#![allow(clippy::duplicate_mod)]\n#[allow(dead_code)]\n#[path='+json.dumps(str(R/'native-gvcf-oracle/artificial_joint.rs'))+'] mod artificial;\n#[allow(dead_code)]\n#[path='+json.dumps(str(R/'native-gvcf-oracle/joint_workflow.rs'))+'] mod joint;\n'+'''fn main(){let a:Vec<_>=std::env::args().skip(1).collect();let result=(||->Result<(),Box<dyn std::error::Error>>{if a.len()!=3{return Err("REF MERGED NEW.vcf".into());}let r=std::fs::read_to_string(&a[0])?;let m=std::fs::read_to_string(&a[1])?;let out=artificial::generate(&r,&m)?;joint::publish(std::path::Path::new(&a[2]),&out)})();if let Err(e)=result{eprintln!("{e}");std::process::exit(2);}}'''
(O/'driver.rs').write_text(rs)
(O/'Cargo.toml').write_text('[package]\nname="artificial-joint-audit"\nversion="0.0.0"\nedition="2024"\n[workspace]\n[[bin]]\nname="driver"\npath="driver.rs"\n[dependencies]\ngatk-rust={path='+json.dumps(str(R))+'}\n')
# Cargo resolves transitive dependencies; no assumptions about its internal
# artifact/dependency directory layout are needed.
env=dict(os.environ,CARGO_HOME=str(R/'.cargo'),RUSTUP_HOME=str(R/'.rustup'))
q=subprocess.run([str(R/'scripts/cargo-local'),'build','--offline','--manifest-path',str(O/'Cargo.toml')],env=env,text=True,capture_output=True)
assert q.returncode==0,q.stderr
q=subprocess.run([str(R/'scripts/cargo-local'),'clippy','--offline','--locked','--manifest-path',str(O/'Cargo.toml'),'--','-D','warnings'],env=env,text=True,capture_output=True)
assert q.returncode==0,q.stderr
D=O/'target/debug/driver'

def run(source,out,reference=F):return subprocess.run(list(map(str,[D,reference,source,out])),text=True,capture_output=True,env={'PATH':''},timeout=30)
def rows(p):return [l for l in p.read_text().splitlines() if not l.startswith('#')]
checks=[];guards=[]
for c in frozen['cases']:
 source=R/'tests/work/cohort-scale-verified'/f'n{c["n"]}-k{c["contributors"]}'/(c['order']+'.merged.g.vcf');assert rows(source)==c['merged_rows'];out=O/f'n{c["n"]}-k{c["contributors"]}-{c["order"]}.vcf';q=run(source,out);assert q.returncode==0,q.stderr
 assert rows(out)==c['final_rows'],(rows(out),c['final_rows']);assert '##source=gatkrs-artificial-joint-internal' in out.read_text()
 assert next(l for l in out.read_text().splitlines() if l.startswith('#CHROM')).split('\t')[9:]==next(l for l in source.read_text().splitlines() if l.startswith('#CHROM')).split('\t')[9:]
 expected=c['final_rows'][0].split('\t');actual=rows(out)[0].split('\t');assert actual[:9]==expected[:9] and actual[9:]==expected[9:]
 checks.append(dict(n=c['n'],contributors=c['contributors'],order=c['order'],source_sha256=sha(source),final_rows=rows(out),all_columns_and_samples_equal=True))
 before=out.read_bytes();q=run(source,out);assert q.returncode!=0 and out.read_bytes()==before;guards.append('overwrite-'+out.name)
source=R/'tests/work/cohort-scale-verified/n12-k6/forward.merged.g.vcf';text=source.read_text();ls=text.splitlines();data=[l for l in ls if not l.startswith('#')];head=[l for l in ls if l.startswith('#')]
mut={'late':text+'broken\n','unknown_source':text.replace('gatkrs-artificial-cohort-diagnostic','unknown'),'wrong_version':text.replace('Version="4.7.0.0"','Version="4.8.0.0"'),'extra_info':text.replace('DP=162\t','DP=162;MQ=60\t'),'extra_variant':text+data[1]+'\n','block_gap':text.replace('END=48','END=47'),'wrong_depth':text.replace('DP=162\t','DP=163\t'),'wrong_ref':text.replace('toy\t49\t.\tA\t','toy\t49\t.\tT\t'),'extra_header':text.replace('#CHROM','##unknown=x\n#CHROM')}
# Width/field failure in late sample; no modified zero-depth/flat input is made.
for label,change in [('late_pl_width',lambda s:s.replace('0,60,600,60,600,600','0,60,600')),('late_gq',lambda s:s.replace(':60:',':59:'))]:
 f=data[1].split('\t');f[-1]=change(f[-1]);mut[label]='\n'.join(head+[data[0],'\t'.join(f),data[2]])+'\n'
for name,value in mut.items():
 d=O/name;d.mkdir();inp=d/'input.g.vcf';inp.write_text(value);out=d/'new.vcf';q=run(inp,out);assert q.returncode!=0 and set(d.iterdir())=={inp},(name,q.stderr);guards.append(dict(case=name,error=q.stderr.strip()))
for suffix in ['.idx','.tbi','.csi']:
 out=O/(suffix+'.vcf');side=pathlib.Path(str(out)+suffix);side.write_text('keep');q=run(source,out);assert q.returncode!=0 and not out.exists() and side.read_text()=='keep';guards.append(suffix)
out=O/'race.vcf';jobs=[subprocess.Popen(list(map(str,[D,F,source,out])),stdout=subprocess.PIPE,stderr=subprocess.PIPE,env={'PATH':''}) for _ in range(2)]
for j in jobs:j.communicate(timeout=30)
assert sorted(j.returncode for j in jobs)==[0,2] and rows(out)==next(c['final_rows'] for c in frozen['cases'] if c['n']==12 and c['contributors']==6);guards.append('race')
# Existing public commands must continue rejecting the larger artificial cohort.
for n in [6,12,32]:
 out=O/f'public-{n}.vcf';q=subprocess.run(list(map(str,[R/'target/debug/gatkrs','GenotypeGVCFs','--rust-experimental','true','--rust-cohort-size',n,'-R',F,'-V',source,'-O',out,'--create-output-variant-index','false'])),capture_output=True,text=True,env={'PATH':''});assert q.returncode!=0 and not out.exists();guards.append('public-'+str(n))
report=dict(checks=checks,guards=guards,reference_sha256=sha(F),frozen_sha256=sha(R/'docs/cohort-scale-diagnostic-results.json'),scope='internal artificial merged profile; no CLI admission, no runtime Java or expected-result lookup')
(O/'results.json').write_text(json.dumps(report,indent=2)+'\n');print('PASS',len(checks),'complete rows;',len(guards),'guards')
