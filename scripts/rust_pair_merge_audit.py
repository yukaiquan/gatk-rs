#!/usr/bin/env python3
"""Saved approved gVCF only: explicit Rust pair merger versus frozen original rows."""
import argparse, hashlib, json, resource, signal, subprocess
from pathlib import Path
R=Path(__file__).resolve().parents[1]
p=argparse.ArgumentParser(description=__doc__);p.add_argument('--out',required=True,type=Path);a=p.parse_args()
O=a.out.resolve();O.mkdir(parents=True,exist_ok=False)
B=R/'target/debug/gatkrs';ref=R/'tests/work/nonref-likelihoods/balanced24/ref.fa'
S=R/'tests/work/haplotype-cli-final/balanced24.g.vcf'
refs={n:R/f'tests/work/hc-reference-final/{n}.g.vcf' for n in ['depth1q20','depth3q30','tail8']}
m=json.loads((R/'docs/original-rust-pair-baseline.json').read_text())
def rows(p):return [l for l in p.read_text().splitlines() if not l.startswith('#')]
for path,sha in m['input_sha256'].items():assert hashlib.sha256(Path(path).read_bytes()).hexdigest()==sha
assert rows(S)==rows(R/'tests/work/isolated-snp-gvcf-v1/balanced24/original.g.vcf')
for n,r in refs.items():assert rows(r)==rows(R/f'tests/work/reference-only-bam/{n}/GVCF.vcf')
hashes={str(p.relative_to(R)):hashlib.sha256(p.read_bytes()).hexdigest() for p in [ref,S,*refs.values()]}
def cmd(paths,dest):return list(map(str,[B,'CombineGVCFs','--rust-experimental','true','--rust-input-mode','rust-pair','-R',ref,'-V',paths[0],'-V',paths[1],'-O',dest,'--create-output-variant-index','false']))
def run(c,pre=None):return subprocess.run(c,env={'PATH':''},capture_output=True,text=True,timeout=30,preexec_fn=pre)
checks=[];guards=[]
for c in m['cases']:
 d=O/(c['case']+c['order']);d.mkdir();paths=[S,refs[c['case']]]
 if c['order']=='RS':paths.reverse()
 dest=d/'merged.g.vcf';q=run(cmd(paths,dest));assert q.returncode==0,q.stderr
 assert rows(dest)==c['merged_rows'],c['case']
 assert '##GATKCommandLine=' not in dest.read_text()
 assert '##source=gatk-rust-native-combine-dev' in dest.read_text()
 saved=dest.read_bytes();assert run(cmd(paths,dest)).returncode!=0 and dest.read_bytes()==saved
 final=d/'final.vcf';q=run(list(map(str,[B,'GenotypeGVCFs','--rust-experimental','true','-R',ref,'-V',dest,'-O',final,'--create-output-variant-index','false'])))
 assert q.returncode!=0 and not final.exists(), 'Genotype contract unexpectedly broadened'
 checks.append({'case':c['case'],'order':c['order'],'exact_merged_rows':len(rows(dest)),'truthful_header':True,'genotype_still_rejects':True})
for name,mutate in {
 'wrong_source':lambda s:s.replace('gatk-rust-isolated-snp-development','unknown'),
 'duplicate_sample':lambda s:s.replace('\tsample\n','\tREF\n'),
 'wrong_contig':lambda s:s.replace('chr1','chr2'),
 'late_damage':lambda s:s+'broken\n',
 'duplicate_event':lambda s:s+next(l for l in s.splitlines() if not l.startswith('#') and ',<NON_REF>' in l)+'\n',
 'shifted_start':lambda s:s.replace('chr1\t301\t','chr1\t302\t'),
 'missing_field':lambda s:s.replace('465,0,465,501,501,1002','.'),
}.items():
 d=O/name;d.mkdir();bad=d/'bad.g.vcf';bad.write_text(mutate(S.read_text()));dest=d/'new.g.vcf'
 q=run(cmd([bad,refs['depth1q20']],dest));assert q.returncode!=0 and set(d.iterdir())=={bad},(name,q.stderr);guards.append(name)
for name,paths,change in [
 ('two_snp',[S,S],lambda c:c),('two_reference',[refs['depth1q20']]*2,lambda c:c),
 ('mixed_source',[R/'tests/work/isolated-snp-gvcf-v1/balanced24/original.g.vcf',refs['depth1q20']],lambda c:c),
 ('implicit_mode',[S,refs['depth1q20']],lambda c:c[:4]+c[6:]),
 ('unknown_mode',[S,refs['depth1q20']],lambda c:c[:5]+['unknown']+c[6:]),
 ('duplicate_mode',[S,refs['depth1q20']],lambda c:c+['--rust-input-mode','rust-pair'])]:
 d=O/name;d.mkdir();q=run(change(cmd(paths,d/'new.g.vcf')));assert q.returncode!=0 and not list(d.iterdir()),name;guards.append(name)
paths=[S,refs['depth1q20']]
for suffix in ['.idx','.tbi','.csi']:
 d=O/('side'+suffix);d.mkdir();dest=d/'new.g.vcf';side=Path(str(dest)+suffix);side.write_text('keep')
 assert run(cmd(paths,dest)).returncode!=0 and side.read_text()=='keep' and set(d.iterdir())=={side};guards.append(suffix)
d=O/'failure';d.mkdir()
def limit():
 signal.signal(signal.SIGXFSZ,signal.SIG_IGN);resource.setrlimit(resource.RLIMIT_FSIZE,(1,1))
assert run(cmd(paths,d/'new.g.vcf'),limit).returncode!=0 and not list(d.iterdir());guards.append('write_failure')
d=O/'race';d.mkdir();dest=d/'new.g.vcf';ps=[subprocess.Popen(cmd(paths,dest),env={'PATH':''},stdout=subprocess.PIPE,stderr=subprocess.PIPE) for _ in range(2)]
for q in ps:q.communicate(timeout=30)
assert sum(q.returncode==0 for q in ps)==1 and set(d.iterdir())=={dest};assert rows(dest)==m['cases'][0]['merged_rows'];guards.append('race')
for path,sha in hashes.items():assert hashlib.sha256((R/path).read_bytes()).hexdigest()==sha
result={'baseline':'original-rust-pair-baseline.json','input_sha256':hashes,'runtime_PATH':'','comparisons':checks,'guards':guards,'new_BAM_or_caller':False,'genotype_connected':False}
(O/'results.json').write_text(json.dumps(result,indent=2)+'\n');print('PASS',len(checks),'complete merged comparisons;',len(guards),'guards')
