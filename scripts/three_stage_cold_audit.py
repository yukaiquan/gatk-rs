#!/usr/bin/env python3
"""Acceptance harness, not a product wrapper: fresh installed CLI, saved approved BAMs only."""
import argparse, hashlib, json, resource, signal, subprocess
from pathlib import Path
R=Path(__file__).resolve().parents[1]
p=argparse.ArgumentParser(description=__doc__);p.add_argument('--bin',type=Path,required=True);p.add_argument('--out',type=Path,required=True);a=p.parse_args()
B=a.bin.resolve();O=a.out.resolve()
assert B.is_file() and not B.is_relative_to(R) and not O.is_relative_to(R)
O.mkdir(parents=True,exist_ok=False)
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def rows(p):return [s for s in p.read_text().splitlines() if not s.startswith('#')]
def run(c,pre=None):return subprocess.run(list(map(str,c)),env={'PATH':''},cwd=O,capture_output=True,text=True,timeout=60,preexec_fn=pre)
snp=next(c for c in json.loads((R/'docs/isolated-snp-gvcf-results.json').read_text())['native'] if c['case']=='balanced24')
refs={c['case']:c for c in json.loads((R/'docs/reference-only-bam-results.json').read_text())['comparisons'] if c['mode']=='blocks' and c['case'] in ['depth1q20','depth3q30','tail8']}
m=json.loads((R/'docs/original-rust-pair-baseline.json').read_text());hashes={}
for file,h in snp['input_hashes'].items():assert sha(Path(file))==h;hashes[file]=h
for n,c in refs.items():
 for name,h in c['input_hashes'].items():
  file=R/f'tests/work/ref-confidence-native-v2/{n}'/name;assert sha(file)==h;hashes[str(file)]=h
for file,h in m['input_sha256'].items():assert sha(Path(file))==h
ref=R/'tests/work/nonref-likelihoods/balanced24/ref.fa';bam=R/'tests/work/nonref-likelihoods/balanced24/reads.bam'
checks=[];commands=[];guards=[]
def hc(bam,ref,dest,pure=False):
 c=[B,'HaplotypeCaller','--rust-experimental','true','-R',ref,'-I',bam,'-L','chr1:301-750','-ERC','GVCF','-O',dest,'--create-output-variant-index','false']
 return c+(['--rust-reference-only','true'] if pure else [])
def merge(paths,dest):return [B,'CombineGVCFs','--rust-experimental','true','--rust-input-mode','rust-pair','-R',ref,'-V',paths[0],'-V',paths[1],'-O',dest,'--create-output-variant-index','false']
def genotype(src,dest):return [B,'GenotypeGVCFs','--rust-experimental','true','--rust-input-mode','rust-pair','-R',ref,'-V',src,'-O',dest,'--create-output-variant-index','false']
for oracle in m['cases']:
 name=oracle['case'];order=oracle['order'];d=O/(name+order);d.mkdir()
 s=d/'snp.g.vcf';r=d/'reference.g.vcf';merged=d/'merged.g.vcf';final=d/'final.vcf'
 rf=R/f'tests/work/ref-confidence-native-v2/{name}'
 assert sha(rf/'ref.fa')==sha(ref)
 pairs=[s,r] if order=='SR' else [r,s]
 stages=[('snp',hc(bam,ref,s),s,snp['original_gvcf_rows'],'gatk-rust-isolated-snp-development'),('reference',hc(rf/'reads.bam',rf/'ref.fa',r,True),r,refs[name]['rows'],'gatk-rust-reference-only-development'),('merge',merge(pairs,merged),merged,oracle['merged_rows'],'gatk-rust-native-combine-dev'),('genotype',genotype(merged,final),final,oracle['final_rows'],'gatk-rust-native-joint-dev')]
 result={'case':name,'order':order,'stages':[]}
 for stage,c,dest,expected,source in stages:
  assert not dest.exists();q=run(c);assert q.returncode==0,(name,stage,q.stderr)
  assert rows(dest)==expected,(name,stage,rows(dest),expected)
  sources=[l for l in dest.read_text().splitlines() if l.startswith('##source=')]
  if source:assert '##source='+source in sources
  assert '##GATKCommandLine=' not in dest.read_text()
  content=dest.read_bytes();q=run(c);assert q.returncode!=0 and dest.read_bytes()==content
  result['stages'].append({'stage':stage,'rows':len(expected),'exact_data_rows':True,'sha256':sha(dest),'sources':sources,'preserves_existing':True})
  commands.append({'case':name,'order':order,'stage':stage,'argv':list(map(str,c))})
 assert set(d.iterdir())=={s,r,merged,final};checks.append(result)
# Failures use missing paths/options and existing valid products; no new/revised BAM.
base=O/'depth1q20SR'
for name,c in [('missing_bam',hc(O/'absent.bam',ref,O/'bad.g.vcf')),('missing_reference_mode',hc(R/'tests/work/ref-confidence-native-v2/depth1q20/reads.bam',ref,O/'bad.g.vcf')),('missing_merged',genotype(O/'absent.g.vcf',O/'bad.vcf'))]:
 before=set(O.iterdir());q=run(c);assert q.returncode!=0 and set(O.iterdir())==before,(name,q.stderr);guards.append(name)
for name,c in [('caller',hc(bam,ref,O/'bad.g.vcf')),('merge',merge([base/'snp.g.vcf',base/'reference.g.vcf'],O/'bad.g.vcf')),('genotype',genotype(base/'merged.g.vcf',O/'bad.vcf'))]:
 def limit():signal.signal(signal.SIGXFSZ,signal.SIG_IGN);resource.setrlimit(resource.RLIMIT_FSIZE,(1,1))
 before=set(O.iterdir());q=run(c,limit);assert q.returncode!=0 and set(O.iterdir())==before,(name,q.stderr);guards.append(name+'_write_failure')
for file,h in hashes.items():assert sha(Path(file))==h
result={'binary':str(B),'binary_sha256':sha(B),'working_directory':str(O),'runtime_PATH':'','input_sha256':hashes,'baseline':'e9916c1 original-rust-pair-baseline.json','checks':checks,'guards':guards,'commands':commands,'new_or_modified_BAM':False,'runtime_java_or_python_invoked':False,'harness':'Python runs/verifies CLI only; not an algorithm or runtime fallback','scope':'Saved approved unpaired single SNP + explicit pure-reference; no paired/multisite/flat-block-overlap tests','build':'Fresh install root and target; existing Rust toolchain and Cargo dependency cache'}
(O/'results.json').write_text(json.dumps(result,indent=2)+'\n');print('PASS',len(checks),'fresh four-invocation chains;',sum(len(c['stages']) for c in checks),'exact stage outputs;',len(guards),'failure checks')
