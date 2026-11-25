#!/usr/bin/env python3
"""Independent disk input only: no single-sample inputs passed to Rust."""
import argparse,json,pathlib,subprocess,hashlib,shutil,gzip
import pysam
R=pathlib.Path(__file__).resolve().parents[1];p=argparse.ArgumentParser();p.add_argument('--oracle',type=pathlib.Path,default=R/'tests/work/artificial-long-shard-v2');p.add_argument('--rust',type=pathlib.Path,default=R/'tests/work/artificial-long-rust-v3');p.add_argument('--out',type=pathlib.Path,required=True);a=p.parse_args();O=a.out.resolve();O.mkdir(parents=True,exist_ok=False)
D=a.oracle.resolve();M=a.rust.resolve();gold=json.loads((D/'results.json').read_text());sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest();assert sha(D/'ref.fa')==gold['reference_sha256']
rs='#[allow(dead_code)]\n#[path='+json.dumps(str(R/'native-gvcf-oracle/artificial_long_shard.rs'))+'] mod shard;\n'+'''fn main(){let a:Vec<_>=std::env::args().skip(1).collect();let result=(||->Result<(),Box<dyn std::error::Error>>{if a.len()!=6{return Err("REF TARGET SOURCE CSI MERGED NEW.vcf".into());}let mut session=gatk_rust::reference_session::Session::open(std::path::Path::new(&a[0]))?;let target=a[1].parse()?;let source=match a[2].as_str(){"original"=>shard::MergedSource::Original,"rust"=>shard::MergedSource::Rust,_=>return Err("source".into())};let text=shard::genotype_file(&mut session,target,std::path::Path::new(&a[4]),source,a[3]=="true")?;gatk_rust::output_pair::write_new_file(std::path::Path::new(&a[5]),text.as_bytes())?;Ok(())})();if let Err(e)=result{eprintln!("{e}");std::process::exit(2);}}'''
(O/'main.rs').write_text(rs);(O/'Cargo.toml').write_text('[package]\nname="artificial-merged-long-audit"\nversion="0.0.0"\nedition="2024"\n[workspace]\n[[bin]]\nname="driver"\npath="main.rs"\n[dependencies]\ngatk-rust={path='+json.dumps(str(R))+'}\n')
for command in [['build','--offline'],['clippy','--offline','--locked']]:
 q=subprocess.run([str(R/'scripts/cargo-local'),*command,'--manifest-path',str(O/'Cargo.toml')]+(['--','-D','warnings'] if command[0]=='clippy' else []),capture_output=True,text=True);assert q.returncode==0,q.stderr
B=O/'target/debug/driver';F=D/'ref.fa'
def run(inp,out,source='rust',target=0,csi=False,ref=F):return subprocess.run(list(map(str,[B,ref,target,source,str(csi).lower(),inp,out])),capture_output=True,text=True,env={'PATH':''})
def rows(p):return [l for l in p.read_text().splitlines() if not l.startswith('#')]
checks=[];queries=[];guards=[]
for c in gold['cases']:
 target=['artificialA','artificialB'].index(c['contig']);tag=c['contig']+'-'+c['order']
 for source,path in [('original',D/c['contig']/(c['order']+'.merged.g.vcf')),('rust',M/(tag+'.merged.g.vcf'))]:
  assert rows(path)==c['merged_rows'];out=O/(tag+'-'+source+'.vcf');q=run(path,out,source,target);assert q.returncode==0,q.stderr;assert rows(out)==c['final_rows'];checks.append({'case':tag,'source':source,'transport':'plain','sha256':sha(path),'final_rows':rows(out)})
  before=out.read_bytes();q=run(path,out,source,target);assert q.returncode!=0 and out.read_bytes()==before;guards.append('existing-'+out.name)
  compressed=O/(tag+'-'+source+'.g.vcf.gz');pysam.tabix_compress(str(path),str(compressed),force=False)
  q=subprocess.run(list(map(str,[R/'target/debug/gatkrs','IndexFeatureFile','--rust-index-format','CSI','-I',compressed])),capture_output=True,text=True);assert q.returncode==0,q.stderr
  out=O/(tag+'-'+source+'-bgzf.vcf');q=run(compressed,out,source,target,True);assert q.returncode==0,q.stderr;assert rows(out)==c['final_rows'];checks.append({'case':tag,'source':source,'transport':'BGZF+nativeCSI','sha256':sha(compressed),'final_rows':rows(out)})
  with pysam.TabixFile(str(compressed),index=str(compressed)+'.csi') as t:
   found=list(t.fetch(c['contig'],c['position']-1,c['position']));assert found==[c['merged_rows'][2]];assert list(t.fetch(c['contig'],0,100))==[];queries.append({'case':tag,'source':source,'site_rows':found,'empty_query':True})
base=M/'artificialA-AB.merged.g.vcf';text=base.read_text();ls=text.splitlines();data=[l for l in ls if not l.startswith('#')];head=[l for l in ls if l.startswith('#')]
wrong=data[2].split('\t');wrong[3]=next(b for b in 'ACGT' if b!=wrong[3]);badref='\n'.join(head+data[:2]+['\t'.join(wrong)]+data[3:])+'\n'
mut={'late':text+'broken\n','missing_last':'\n'.join(ls[:-1])+'\n','truncated':text[:-12],'unknown_schema':text.replace('#CHROM','##unknown=x\n#CHROM'),'wrong_ref':badref,'wrong_depth':text.replace('DP=22\t','DP=23\t'),'wrong_source':text.replace('gatkrs-artificial-long-shard-merge','CombineGVCFs')}
for name,value in mut.items():
 inp=O/(name+'.g.vcf');inp.write_text(value);out=O/(name+'.vcf');q=run(inp,out);assert q.returncode!=0 and not out.exists(),name;guards.append({'case':name,'error':q.stderr.strip()})
compressed=O/'artificialA-AB-rust.g.vcf.gz';original=compressed.read_bytes()
for name,value in [('no_eof',original[:-28]),('bad_crc',original[:-36]+bytes([original[-36]^1])+original[-35:]),('ordinary_gzip',gzip.compress(text.encode()))]:
 inp=O/(name+'.g.vcf.gz');inp.write_bytes(value);shutil.copyfile(str(compressed)+'.csi',str(inp)+'.csi');out=O/(name+'.vcf');q=run(inp,out,csi=True);assert q.returncode!=0 and not out.exists(),name;guards.append({'case':name,'error':q.stderr.strip()})
for kind in ['bad_csi','ambiguous','missing_csi']:
 inp=O/(kind+'.g.vcf.gz');shutil.copyfile(compressed,inp)
 if kind!='missing_csi':pathlib.Path(str(inp)+'.csi').write_bytes(pathlib.Path(str(compressed)+'.csi').read_bytes()[:-1] if kind=='bad_csi' else pathlib.Path(str(compressed)+'.csi').read_bytes())
 if kind=='ambiguous':pathlib.Path(str(inp)+'.tbi').write_text('unexpected')
 out=O/(kind+'.vcf');q=run(inp,out,csi=True);assert q.returncode!=0 and not out.exists();guards.append({'case':kind,'error':q.stderr.strip()})
# Correctly checksummed but different reference must still fail input REF checks.
wrongdir=O/'wrong-reference';wrongdir.mkdir();wrongfa=wrongdir/'ref.fa';raw=bytearray(F.read_bytes());entry=pathlib.Path(str(F)+'.fai').read_text().splitlines()[0].split('\t');pos=gold['cases'][0]['position'];offset=int(entry[2])+(pos-1)//int(entry[3])*int(entry[4])+(pos-1)%int(entry[3]);raw[offset]=ord('C') if raw[offset]!=ord('C') else ord('A');wrongfa.write_bytes(raw);shutil.copyfile(str(F)+'.fai',str(wrongfa)+'.fai')
seqs={};name=None
for line in raw.decode().splitlines():
 if line.startswith('>'):name=line[1:];seqs[name]=''
 else:seqs[name]+=line
wrongfa.with_suffix('.dict').write_text('@HD\tVN:1.6\n'+''.join(f'@SQ\tSN:{n}\tLN:{len(seq)}\tM5:{hashlib.md5(seq.encode()).hexdigest()}\n' for n,seq in seqs.items()))
for name,ref in [('wrong_reference',wrongfa),('bad_m5',R/'tests/work/artificial-long-rust-v3/bad-m5/ref.fa')]:
 out=O/(name+'.vcf');q=run(base,out,ref=ref);assert q.returncode!=0 and not out.exists();guards.append({'case':name,'error':q.stderr.strip()})
report={'checks':checks,'queries':queries,'guards':guards,'reference_sha256':sha(F),'scope':'independent merged input only; exact artificial contract; structural CSI with full sequential data scan, no association guarantee','runtime_PATH':''};(O/'results.json').write_text(json.dumps(report,indent=2)+'\n');print('PASS',len(checks),'complete rows;',len(queries)*2,'HTSlib queries;',len(guards),'guards')
