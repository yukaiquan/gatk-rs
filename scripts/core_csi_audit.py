#!/usr/bin/env python3
"""Compress saved approved gVCFs without rewriting records; test native input transport."""
import argparse,gzip,hashlib,json,resource,signal,subprocess
import pysam
from pathlib import Path
from bam_fixtures import bgzf
R=Path(__file__).resolve().parents[1];p=argparse.ArgumentParser();p.add_argument('--out',required=True,type=Path);a=p.parse_args();O=a.out.resolve();O.mkdir(parents=True,exist_ok=False);B=R/'target/debug/gatkrs'
def rows(p):return [l for l in p.read_text().splitlines() if not l.startswith('#')]
def run(c,pre=None):return subprocess.run(list(map(str,c)),env={'PATH':''},capture_output=True,text=True,timeout=30,preexec_fn=pre)
def pack(src,dest):
 data=src.read_bytes();dest.write_bytes(bgzf(data,1000));assert gzip.decompress(dest.read_bytes())==data
 q=run([B,'IndexFeatureFile','-I',dest,'--rust-index-format','CSI']);assert q.returncode==0,q.stderr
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

old_combine=combine;old_genotype=genotype
def combine(*args):return old_combine(*args)+['--rust-index-format','CSI']
def genotype(*args):return old_genotype(*args)+['--rust-index-format','CSI']
queries=0
for name,ref,inputs,mrows,frows,mode in jobs:
 d=O/name;d.mkdir();z=[pack(src,d/f'{i}.g.vcf.gz') for i,src in enumerate(inputs)]
 for path,src in zip(z,inputs):
  assert not Path(str(path)+'.tbi').exists()
  # Exact CSI path prevents implicit TBI fallback.
  with pysam.TabixFile(str(path),index=str(path)+'.csi') as t:assert list(t.fetch('chr1',0,2000))==rows(src)
  queries+=1
 out=d/'merged.g.vcf';q=run(combine(ref,z,out,mode));assert q.returncode==0,q.stderr;assert rows(out)==mrows
 gz=pack(out,d/'merged.g.vcf.gz');final=d/'final.vcf';q=run(genotype(ref,gz,final,mode));assert q.returncode==0,q.stderr;assert rows(final)==frows
 with pysam.TabixFile(str(gz),index=str(gz)+'.csi') as t:
  assert list(t.fetch('chr1',0,2000))==mrows;assert list(t.fetch('chr1',1999,2000))==[]
 queries+=2
 for call,dest in [(combine(ref,z,out,mode),out),(genotype(ref,gz,final,mode),final)]:
  before=dest.read_bytes();assert run(call).returncode!=0 and dest.read_bytes()==before
 checks.append({'case':name,'rust_pair':mode,'complete_merged_and_final_rows':True,'no_overwrite':True})
name,ref,inputs,_,_,mode=jobs[0];base=O/name;valid=(base/'0.g.vcf.gz').read_bytes();idx=(base/'0.g.vcf.gz.csi').read_bytes()
for name,raw,index in [('missing',valid,None),('corrupt_index',valid,b'bad'),('wrong_magic',valid,bgzf(b'TBI\1')),('gzip',gzip.compress(inputs[0].read_bytes()),idx),('no_eof',valid[:-28],idx),('crc',valid[:-8]+bytes([valid[-8]^1])+valid[-7:],idx),('truncated',valid[:-4],idx)]:
 d=O/('bad-'+name);d.mkdir();v=d/'bad.g.vcf.gz';v.write_bytes(raw)
 if index is not None:Path(str(v)+'.csi').write_bytes(index)
 before=set(d.iterdir())
 for c in [combine(ref,[v,base/'1.g.vcf.gz'],d/'new.g.vcf',mode),genotype(ref,v,d/'new.vcf',mode)]:assert run(c).returncode!=0 and set(d.iterdir())==before,name
 guards.append(name)
for suffix in ['.tbi','.idx']:
 d=O/('conflict'+suffix);d.mkdir();v=d/'bad.g.vcf.gz';v.write_bytes(valid);Path(str(v)+'.csi').write_bytes(idx);Path(str(v)+suffix).write_bytes(b'bad');before=set(d.iterdir());assert run(combine(ref,[v,base/'1.g.vcf.gz'],d/'new.g.vcf',False)).returncode!=0 and set(d.iterdir())==before;guards.append(suffix)
for name,c in [('default_does_not_use_CSI',old_combine(ref,[base/'0.g.vcf.gz',base/'1.g.vcf.gz'],O/'bad.g.vcf',False)),('plain_CSI',combine(ref,inputs,O/'bad.g.vcf',False)),('unknown',old_genotype(ref,base/'merged.g.vcf.gz',O/'bad.vcf',False)+['--rust-index-format','X']),('duplicate',genotype(ref,base/'merged.g.vcf.gz',O/'bad.vcf',False)+['--rust-index-format','CSI'])]:
 before=set(O.iterdir());assert run(c).returncode!=0 and set(O.iterdir())==before;guards.append(name)
for tool in ['combine','genotype']:
 d=O/(tool+'-failure');d.mkdir();c=combine(ref,[base/'0.g.vcf.gz',base/'1.g.vcf.gz'],d/'new.g.vcf',False) if tool=='combine' else genotype(ref,base/'merged.g.vcf.gz',d/'new.vcf',False)
 def limit():signal.signal(signal.SIGXFSZ,signal.SIG_IGN);resource.setrlimit(resource.RLIMIT_FSIZE,(1,1))
 assert run(c,limit).returncode!=0 and not list(d.iterdir());guards.append(tool+'_write_failure')
# Original behavior for CSI-only inputs is separate from the Rust extension.
jar=R/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar';J=['java','-XX:-UsePerfData','-Xmx512m','-jar',str(jar)];probe=[]
for tool,src in [('CombineGVCFs',base/'0.g.vcf.gz'),('GenotypeGVCFs',base/'merged.g.vcf.gz')]:
 c=J+[tool,'-R',str(ref),'-V',str(src),'-O',str(O/(tool+'-original.vcf')),'--create-output-variant-index','false']
 if tool=='CombineGVCFs':c+=['-V',str(inputs[1])]
 q=subprocess.run(c,capture_output=True,text=True);probe.append({'tool':tool,'exit':q.returncode,'stderr_tail':q.stderr[-1500:]})
result={'comparisons':checks,'guards':guards,'HTSlib_explicit_CSI_queries':queries,'pysam':pysam.__version__,'original_CSI_probe':probe,'scope':'Small approved single SNP only; structural CSI + full scan; no long-contig caller claim'}
(O/'results.json').write_text(json.dumps(result,indent=2)+'\n');print('PASS',len(checks),'comparisons;',queries,'queries;',len(guards),'guards; original',[(x['tool'],x['exit']) for x in probe])
