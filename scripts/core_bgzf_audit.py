#!/usr/bin/env python3
"""Compress saved approved gVCFs without rewriting records; test native input transport."""
import argparse,gzip,hashlib,json,resource,signal,subprocess
from pathlib import Path
from bam_fixtures import bgzf
R=Path(__file__).resolve().parents[1];p=argparse.ArgumentParser();p.add_argument('--out',required=True,type=Path);a=p.parse_args();O=a.out.resolve();O.mkdir(parents=True,exist_ok=False);B=R/'target/debug/gatkrs'
def rows(p):return [l for l in p.read_text().splitlines() if not l.startswith('#')]
def run(c,pre=None):return subprocess.run(list(map(str,c)),env={'PATH':''},capture_output=True,text=True,timeout=30,preexec_fn=pre)
def pack(src,dest):
 data=src.read_bytes();dest.write_bytes(bgzf(data,1000));assert gzip.decompress(dest.read_bytes())==data
 q=run([B,'IndexFeatureFile','-I',dest]);assert q.returncode==0,q.stderr
 return dest
checks=[];guards=[];jobs=[]
m=json.loads((R/'docs/core-gvcf-acceptance.json').read_text())
for c in m['cases']:
 for path,h in c['untouched_original_input_hashes'].items():assert hashlib.sha256(Path(path).read_bytes()).hexdigest()==h
 inputs=list(map(Path,c['untouched_original_input_hashes']))
 for order in c['orders']:jobs.append((c['case']+''.join(map(str,order['order'])),R/'tests/work/core-acceptance-native/ref.fa',[inputs[int(i)] for i in order['order']],order['original_merged_rows'],order['original_final_rows'],False))
m=json.loads((R/'docs/original-rust-pair-baseline.json').read_text())
for c in m['cases']:
 inputs=[R/'tests/work/haplotype-cli-final/balanced24.g.vcf',R/f"tests/work/hc-reference-final/{c['case']}.g.vcf"]
 if c['order']=='RS':inputs.reverse()
 jobs.append((c['case']+c['order'],R/'tests/work/nonref-likelihoods/balanced24/ref.fa',inputs,c['merged_rows'],c['final_rows'],True))
def combine(ref,inputs,out,mode):return [B,'CombineGVCFs','--rust-experimental','true','-R',ref,'-V',inputs[0],'-V',inputs[1],'-O',out,'--create-output-variant-index','false']+(['--rust-input-mode','rust-pair'] if mode else [])
def genotype(ref,src,out,mode):return [B,'GenotypeGVCFs','--rust-experimental','true','-R',ref,'-V',src,'-O',out,'--create-output-variant-index','false']+(['--rust-input-mode','rust-pair'] if mode else [])
for name,ref,inputs,merged_rows,final_rows,mode in jobs:
 d=O/name;d.mkdir();z=[pack(src,d/f'{i}.g.vcf.gz') for i,src in enumerate(inputs)];out=d/'merged.g.vcf';q=run(combine(ref,z,out,mode));assert q.returncode==0,q.stderr;assert rows(out)==merged_rows
 gz=pack(out,d/'merged.g.vcf.gz');final=d/'final.vcf';q=run(genotype(ref,gz,final,mode));assert q.returncode==0,q.stderr;assert rows(final)==final_rows
 for c,dest in [(combine(ref,z,out,mode),out),(genotype(ref,gz,final,mode),final)]:
  before=dest.read_bytes();assert run(c).returncode!=0 and dest.read_bytes()==before
 checks.append({'case':name,'rust_pair':mode,'merged_rows':len(merged_rows),'final_rows':len(final_rows),'entire_rows_exact':True,'no_overwrite':True})
# Use one already approved original input pair for malformed transport only.
name,ref,inputs,_,_,mode=jobs[0];base=O/name;data=inputs[0].read_bytes();valid=bgzf(data,1000);idx=(base/'0.g.vcf.gz.tbi').read_bytes()
for name,raw,index in [('no_index',valid,None),('bad_index',valid,b'bad'),('gzip',gzip.compress(data,mtime=0),idx),('no_eof',valid[:-28],idx),('truncated',valid[:-4],idx),('crc',valid[:-8]+bytes([valid[-8]^1])+valid[-7:],idx),('plain_disguised',data,idx),('decoded_limit',bgzf(b'X'*(1048577),1000),idx)]:
 d=O/('bad-'+name);d.mkdir();bad=d/'bad.g.vcf.gz';bad.write_bytes(raw)
 if index is not None:Path(str(bad)+'.tbi').write_bytes(index)
 before=set(d.iterdir());q=run(combine(ref,[bad,inputs[1]],d/'new.g.vcf',False));assert q.returncode!=0 and set(d.iterdir())==before,(name,q.stderr)
 q=run(genotype(ref,bad,d/'new.vcf',False));assert q.returncode!=0 and set(d.iterdir())==before,(name,q.stderr);guards.append(name)
for suffix in ['.csi','.idx']:
 d=O/('ambiguous'+suffix);d.mkdir();bad=d/'bad.g.vcf.gz';bad.write_bytes(valid);Path(str(bad)+'.tbi').write_bytes(idx);Path(str(bad)+suffix).write_bytes(b'bad');before=set(d.iterdir());assert run(combine(ref,[bad,inputs[1]],d/'new.g.vcf',False)).returncode!=0 and set(d.iterdir())==before;guards.append(suffix)
for tool in ['combine','genotype']:
 d=O/('write-'+tool);d.mkdir();c=combine(ref,[base/'0.g.vcf.gz',base/'1.g.vcf.gz'],d/'new.g.vcf',False) if tool=='combine' else genotype(ref,base/'merged.g.vcf.gz',d/'new.vcf',False)
 def limit():signal.signal(signal.SIGXFSZ,signal.SIG_IGN);resource.setrlimit(resource.RLIMIT_FSIZE,(1,1))
 assert run(c,limit).returncode!=0 and not list(d.iterdir());guards.append(tool+'_write_failure')
result={'checks':checks,'guards':guards,'runtime_PATH':'','new_BAM_or_caller':False,'index_contract':'TBI structural validation plus complete BGZF scan, not indexed seeking/association validation','ordinary_output_only':True}
(O/'results.json').write_text(json.dumps(result,indent=2)+'\n');print('PASS',len(checks),'full merge/final comparisons;',len(guards),'guards')
