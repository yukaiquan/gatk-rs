#!/usr/bin/env python3
"""Consume saved Rust-pair merges; compare frozen original final rows, no caller/Java."""
import argparse, hashlib, json, resource, signal, subprocess
from pathlib import Path
R=Path(__file__).resolve().parents[1]
p=argparse.ArgumentParser(description=__doc__);p.add_argument('--out',type=Path,required=True);a=p.parse_args()
O=a.out.resolve();O.mkdir(parents=True,exist_ok=False)
B=R/'target/debug/gatkrs';ref=R/'tests/work/nonref-likelihoods/balanced24/ref.fa'
m=json.loads((R/'docs/original-rust-pair-baseline.json').read_text())
def rows(p):return [l for l in p.read_text().splitlines() if not l.startswith('#')]
def cmd(src,dest):return list(map(str,[B,'GenotypeGVCFs','--rust-experimental','true','--rust-input-mode','rust-pair','-R',ref,'-V',src,'-O',dest,'--create-output-variant-index','false']))
def run(c,pre=None):return subprocess.run(c,env={'PATH':''},capture_output=True,text=True,timeout=30,preexec_fn=pre)
checks=[];guards=[];hashes={}
for c in m['cases']:
 src=R/f"tests/work/rust-pair-merge-v2/{c['case']}{c['order']}/merged.g.vcf"
 assert rows(src)==c['merged_rows'];hashes[str(src.relative_to(R))]=hashlib.sha256(src.read_bytes()).hexdigest()
 d=O/(c['case']+c['order']);d.mkdir();dest=d/'final.vcf';q=run(cmd(src,dest));assert q.returncode==0,q.stderr
 assert rows(dest)==c['final_rows'],(c['case'],rows(dest),c['final_rows'])
 before=dest.read_bytes();assert run(cmd(src,dest)).returncode!=0 and dest.read_bytes()==before
 q=run(cmd(src,d/'default.vcf')[:4]+cmd(src,d/'default.vcf')[6:]);assert q.returncode!=0 and not (d/'default.vcf').exists()
 checks.append({'case':c['case'],'order':c['order'],'complete_final_rows_exact':True,'default_still_rejects':True})
src=R/'tests/work/rust-pair-merge-v2/depth1q20SR/merged.g.vcf';text=src.read_text()
def site_change(s,change):
 lines=s.splitlines();i=next(i for i,l in enumerate(lines) if not l.startswith('#') and ',<NON_REF>' in l);f=lines[i].split('\t');change(f);lines[i]='\t'.join(f);return '\n'.join(lines)+'\n'
for name,mutate in {
 'source_unknown':lambda s:s.replace('##source=gatk-rust-native-combine-dev','##source=unknown'),
 'source_duplicate':lambda s:s.replace('##source=gatk-rust-native-combine-dev','##source=gatk-rust-native-combine-dev\n##source=gatk-rust-native-combine-dev'),
 'source_original':lambda s:s.replace('##source=gatk-rust-native-combine-dev','##source=CombineGVCFs'),
 'fake_provenance':lambda s:s.replace('#CHROM','##GATKCommandLine=<ID=HaplotypeCaller,Version="4.7.0.0">\n#CHROM'),
 'missing_declaration':lambda s:'\n'.join(l for l in s.splitlines() if not l.startswith('##FORMAT=<ID=AD,'))+'\n',
 'wrong_cardinality':lambda s:s.replace('ID=AD,Number=R','ID=AD,Number=1'),
 'late_damage':lambda s:s+'broken\n',
 'extra_event':lambda s:s+next(l for l in s.splitlines() if not l.startswith('#') and ',<NON_REF>' in l)+'\n',
 'wrong_depth':lambda s:site_change(s,lambda f:f.__setitem__(7,f[7].replace('DP=25','DP=26'))),
 'missing_fields':lambda s:site_change(s,lambda f:f.__setitem__(9,'./.')),
 'wrong_sample_depth':lambda s:site_change(s,lambda f:f.__setitem__(9,f[9].replace(':1:',':2:',1))),
 'wrong_contig':lambda s:s.replace('chr1','chr2'),
}.items():
 d=O/name;d.mkdir();bad=d/'bad.g.vcf';bad.write_text(mutate(text));dest=d/'new.vcf';q=run(cmd(bad,dest));assert q.returncode!=0 and set(d.iterdir())=={bad},(name,q.stderr);guards.append(name)
# A source label alone must not admit the older original-derived merged schema.
old=R/'tests/work/original-rust-pair-baseline/depth1q20-SR/merged.g.vcf'
d=O/'spoof_original';d.mkdir();bad=d/'bad.g.vcf';bad.write_text(old.read_text().replace('##source=CombineGVCFs','##source=gatk-rust-native-combine-dev'))
assert run(cmd(bad,d/'new.vcf')).returncode!=0 and set(d.iterdir())=={bad};guards.append('spoof_original')
for name,change in {'unknown_mode':lambda c:c[:5]+['unknown']+c[6:], 'duplicate_mode':lambda c:c+['--rust-input-mode','rust-pair']}.items():
 d=O/name;d.mkdir();assert run(change(cmd(src,d/'new.vcf'))).returncode!=0 and not list(d.iterdir());guards.append(name)
d=O/'failure';d.mkdir()
def limit():
 signal.signal(signal.SIGXFSZ,signal.SIG_IGN);resource.setrlimit(resource.RLIMIT_FSIZE,(1,1))
assert run(cmd(src,d/'new.vcf'),limit).returncode!=0 and not list(d.iterdir());guards.append('write_failure')
d=O/'race';d.mkdir();dest=d/'new.vcf';ps=[subprocess.Popen(cmd(src,dest),env={'PATH':''},stdout=subprocess.PIPE,stderr=subprocess.PIPE) for _ in range(2)]
for q in ps:q.communicate(timeout=30)
assert sum(q.returncode==0 for q in ps)==1 and set(d.iterdir())=={dest};assert rows(dest)==m['cases'][0]['final_rows'];guards.append('race')
for path,sha in hashes.items():assert hashlib.sha256((R/path).read_bytes()).hexdigest()==sha
result={'baseline':'original-rust-pair-baseline.json','input_sha256':hashes,'runtime_PATH':'','comparisons':checks,'guards':guards,'new_BAM_or_caller':False,'full_chain_cold_run':False,'scope':'Saved Rust merged artifacts to final VCF only; complete data rows, not headers.'}
(O/'results.json').write_text(json.dumps(result,indent=2)+'\n');print('PASS',len(checks),'complete final-row comparisons;',len(guards),'guards')
