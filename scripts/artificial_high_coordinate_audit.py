#!/usr/bin/env python3
"""Actual >2^29 single-SNP artificial reference; no BAM or translated oracle."""
import argparse, hashlib, json, os, pathlib, shutil, subprocess, time
import pysam
R=pathlib.Path(__file__).resolve().parents[1]
p=argparse.ArgumentParser();p.add_argument('--out',type=pathlib.Path,required=True);a=p.parse_args();O=a.out.resolve();O.mkdir(parents=True,exist_ok=False)
N=(1<<29)+512;POS=(1<<29)+257;NAME='artificialHigh';F=O/'ref.fa';J=R/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar'
def digest(path):
 h=hashlib.sha256()
 with path.open('rb') as f:
  for c in iter(lambda:f.read(1<<20),b''):h.update(c)
 return h.hexdigest()
assert digest(J)=='882e180707e0e6887885853fc486fa54098620fe9a80bdcdaaa655c7e3861365'
assert shutil.disk_usage(O).free > 2*N,'requires at least twice reference size free'
measure=[]
def run(argv,label,ok=True,empty=False):
 start=time.monotonic();peak=0
 with (O/(label+'.stdout')).open('w') as out,(O/(label+'.stderr')).open('w') as err:
  proc=subprocess.Popen(list(map(str,argv)),stdout=out,stderr=err,env={'PATH':''} if empty else None)
  while proc.poll() is None:
   try:
    for l in pathlib.Path(f'/proc/{proc.pid}/status').read_text().splitlines():
     if l.startswith('VmHWM:'):peak=max(peak,int(l.split()[1]))
   except FileNotFoundError:pass
   if time.monotonic()-start>300:proc.kill();raise RuntimeError('300 second budget '+label)
   time.sleep(.05)
 measure.append(dict(label=label,exit=proc.returncode,elapsed_seconds=round(time.monotonic()-start,3),sampled_peak_kib=peak))
 if ok:assert proc.returncode==0,(label,(O/(label+'.stderr')).read_text()[-6000:])
 return proc.returncode
# Real fully allocated sequence, at most ~1 MiB buffered; no sparse holes.
start=time.monotonic();md5=hashlib.md5();line=b'ACGT'*1024;chunk=(line+b'\n')*256;seqchunk=line*256
with F.open('xb') as f:
 header=('>'+NAME+'\n').encode();f.write(header);offset=len(header);remaining=N
 while remaining>=len(seqchunk):f.write(chunk);md5.update(seqchunk);remaining-=len(seqchunk)
 while remaining:
  s=line[:min(remaining,len(line))];f.write(s+b'\n');md5.update(s);remaining-=len(s)
pathlib.Path(str(F)+'.fai').write_text(f'{NAME}\t{N}\t{offset}\t4096\t4097\n')
F.with_suffix('.dict').write_text(f'@HD\tVN:1.6\n@SQ\tSN:{NAME}\tLN:{N}\tM5:{md5.hexdigest()}\n')
reference={'length':N,'position':POS,'size':F.stat().st_size,'allocated_bytes':F.stat().st_blocks*512,'md5':md5.hexdigest(),'sha256':digest(F),'generation_seconds':time.monotonic()-start}
assert reference['allocated_bytes']>=F.stat().st_size
base=lambda pos:'ACGT'[(pos-1)%4]
header=(R/'native-gvcf-oracle/artificial-long-schema.txt').read_text()+f'##contig=<ID={NAME},length={N}>\n'
def block(lo,hi,dp):return f'{NAME}\t{lo}\t.\t{base(lo)}\t<NON_REF>\t.\t.\tEND={hi}\tGT:DP:GQ:MIN_DP:PL\t0/0:{dp}:60:{dp}:0,60,600'
for sample in ['A','B']:
 rows=[block(POS-120,POS-1,10),f'{NAME}\t{POS}\t.\t{base(POS)}\tC,<NON_REF>\t.\t.\tDP=10\tGT:AD:DP:GQ:PL\t0/1:5,5,0:10:80:80,0,80,100,100,160',block(POS+1,POS+20,10)] if sample=='A' else [block(POS-60,POS+59,12)]
 (O/(sample+'.g.vcf')).write_text(header+'#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t'+sample+'\n'+'\n'.join(rows)+'\n')
java=['java','-XX:-UsePerfData','-Xmx768m','-jar',J]
for order in ['AB','BA']:
 run(java+['CombineGVCFs','-R',F,'-V',O/(order[0]+'.g.vcf'),'-V',O/(order[1]+'.g.vcf'),'-O',O/(order+'.original.g.vcf'),'--create-output-variant-index','false'],order+'-original-merge')
 run(java+['GenotypeGVCFs','-R',F,'-V',O/(order+'.original.g.vcf'),'-O',O/(order+'.original.vcf'),'--create-output-variant-index','false'],order+'-original-genotype')
# Separate processes: genotype receives only actual merged file and reference.
rs='#[allow(dead_code)]\n#[path='+json.dumps(str(R/'native-gvcf-oracle/artificial_long_shard.rs'))+'] mod shard;\n#[allow(dead_code)]\n#[path='+json.dumps(str(R/'src/bgzf_output.rs'))+'] mod bgzf;\n'+r'''
fn main()->Result<(),Box<dyn std::error::Error>>{
 let a=std::env::args().skip(1).collect::<Vec<_>>();let mut s=gatk_rust::reference_session::Session::open(std::path::Path::new(&a[1]))?;
 if a[0]=="merge" {let left=std::fs::read_to_string(&a[2])?;let right=std::fs::read_to_string(&a[3])?;let (merged,_)=shard::run_high(&mut s,&left,&right)?;let mut data=Vec::new();bgzf::write(&mut data,merged.as_bytes())?;gatk_rust::output_pair::write_new_file(std::path::Path::new(&a[4]),&data)?;}
 else {let source=if a[2]=="original"{shard::MergedSource::Original}else{shard::MergedSource::Rust};let text=shard::genotype_high_file(&mut s,std::path::Path::new(&a[3]),source,a[4]=="true")?;gatk_rust::output_pair::write_new_file(std::path::Path::new(&a[5]),text.as_bytes())?;}Ok(())}
'''
(O/'main.rs').write_text(rs);(O/'Cargo.toml').write_text('[package]\nname="artificial-high-audit"\nversion="0.0.0"\nedition="2024"\n[workspace]\n[[bin]]\nname="driver"\npath="main.rs"\n[dependencies]\nflate2={version="=1.1.11",default-features=false,features=["rust_backend"]}\ngatk-rust={path='+json.dumps(str(R))+'}\n')
run([R/'scripts/cargo-local','build','--release','--offline','--manifest-path',O/'Cargo.toml'],'build')
B=O/'target/release/driver';G=R/'target/debug/gatkrs';rows=lambda p:[l for l in p.read_text().splitlines() if not l.startswith('#')];checks=[];queries=[];guards=[]
for order in ['AB','BA']:
 merged=O/(order+'.rust.g.vcf.gz');run([B,'merge',F,O/(order[0]+'.g.vcf'),O/(order[1]+'.g.vcf'),merged],order+'-rust-merge',empty=True)
 with pysam.BGZFile(str(merged),'rb') as f:actual=[l for l in f.read().decode().splitlines() if not l.startswith('#')]
 assert actual==rows(O/(order+'.original.g.vcf'))
 assert run([G,'IndexFeatureFile','-I',merged],order+'-tbi-reject',ok=False)!=0;assert not pathlib.Path(str(merged)+'.tbi').exists();guards.append(order+'-TBI')
 run([G,'IndexFeatureFile','--rust-index-format','CSI','-I',merged],order+'-CSI')
 with pysam.TabixFile(str(merged),index=str(merged)+'.csi') as t:
  for lo,hi in [(POS-1,POS),(POS-121,POS+59),(0,100),((1<<29)-1,(1<<29)+1)]:
   expected=[l for l in actual if int(l.split('\t')[1])<=hi and (int(l.split('\t')[7][4:]) if l.split('\t')[7].startswith('END=') else int(l.split('\t')[1]))>lo]
   assert list(t.fetch(NAME,lo,hi))==expected;queries.append({'order':order,'start':lo,'end':hi,'rows':expected})
 for source,inp,csi in [('rust',merged,True),('original',O/(order+'.original.g.vcf'),False)]:
  out=O/(order+'-'+source+'.final.vcf');run([B,'genotype',F,source,inp,str(csi).lower(),out],order+'-'+source+'-independent',empty=True)
  assert rows(out)==rows(O/(order+'.original.vcf'));checks.append({'order':order,'source':source,'merged_rows':actual,'final_rows':rows(out)})
# Late malformed input and existing output cannot publish/replace.
bad=O/'bad.g.vcf';bad.write_text((O/'AB.original.g.vcf').read_text()+'broken\n');out=O/'bad.vcf'
assert run([B,'genotype',F,'original',bad,'false',out],'late-reject',ok=False,empty=True)!=0 and not out.exists();guards.append('late-record')
out=O/'AB-rust.final.vcf';before=out.read_bytes();assert run([B,'genotype',F,'rust',O/'AB.rust.g.vcf.gz','true',out],'overwrite-reject',ok=False,empty=True)!=0 and out.read_bytes()==before;guards.append('no-overwrite')
(O/'results.json').write_text(json.dumps({'reference':reference,'measurements':measure,'checks':checks,'queries':queries,'guards':guards,'source':'honest hand-authored artificial single SNP; no BAM/Caller','runtime_PATH':'','limits':'internal experiment only; CSI structural validation, full scan'},indent=2)+'\n');print('PASS 2 merges, 4 independent final rows, 8 CSI queries, 4 guards')
