#!/usr/bin/env python3
"""Installed CLI, saved synthetic merged gVCFs and frozen original rows only."""
import argparse, hashlib, json, os, resource, signal, subprocess
from pathlib import Path
R=Path(__file__).resolve().parents[1]
p=argparse.ArgumentParser(description=__doc__);p.add_argument('--bin',required=True,type=Path);p.add_argument('--out',required=True,type=Path);a=p.parse_args()
B=a.bin.resolve();O=a.out.resolve();O.mkdir(parents=True,exist_ok=False)
ref=R/'tests/work/core-acceptance-native/ref.fa'
m=json.loads((R/'docs/core-gvcf-acceptance.json').read_text());checks=[];guards=[]
def rows(p):return [x for x in p.read_text().splitlines() if not x.startswith('#')]
def header(p):return next(x for x in p.read_text().splitlines() if x.startswith('#CHROM'))
def cmd(src,dest):return list(map(str,[B,'GenotypeGVCFs','--rust-experimental','true','-R',ref,'-V',src,'-O',dest,'--create-output-variant-index','false']))
def run(c,pre=None):return subprocess.run(c,env={'PATH':''},cwd='/tmp',capture_output=True,text=True,timeout=30,preexec_fn=pre)
for case in m['cases']:
 inputs=[Path(x) for x in case['untouched_original_input_hashes']]
 for f,sha in case['untouched_original_input_hashes'].items():assert hashlib.sha256(Path(f).read_bytes()).hexdigest()==sha
 for order in case['orders']:
  label=''.join(map(str,order['order']));d=O/(case['case']+label);d.mkdir()
  old=R/'tests/work/core-tail-final'/case['case']/('order'+label)
  original=old/'original.g.vcf';assert hashlib.sha256(original.read_bytes()).hexdigest()==order['merge']['original_sha256']
  merged=d/'merged.g.vcf'
  c=list(map(str,[B,'CombineGVCFs','--rust-experimental','true','-R',ref,'-V',inputs[int(order['order'][0])],'-V',inputs[int(order['order'][1])],'-O',merged,'--create-output-variant-index','false']))
  q=run(c);assert q.returncode==0,q.stderr
  assert rows(merged)==order['original_merged_rows']
  for mode,source in [('original',original),('rust',merged)]:
   final=d/(mode+'.vcf');q=run(cmd(source,final));assert q.returncode==0,q.stderr
   assert rows(final)==order['original_final_rows']
   assert header(final).split('\t')[9:]==header(old/'original.vcf').split('\t')[9:]==['A','B']
   before=final.read_bytes();q=run(cmd(source,final));assert q.returncode!=0 and final.read_bytes()==before
   checks.append({'case':case['case'],'order':label,'producer':mode,'merged_rows':len(rows(source)),'final_rows':len(rows(final)),'sample_order':['A','B'],'complete_rows_exact':True,'preserve_existing':True})
source=R/'tests/work/core-tail-final/covered_reference/order01/original.g.vcf';text=source.read_text()
for name,change in {
 'no_opt_in':lambda c:c[:2]+c[4:], 'false_opt_in':lambda c:c[:3]+['false']+c[4:],
 'no_index_flag':lambda c:c[:-2], 'enable_index':lambda c:c[:-1]+['true'],
 'unknown':lambda c:c+['--unknown','true'], 'duplicate_input':lambda c:c+['-V',str(source)],
 'duplicate_reference':lambda c:c+['-R',str(ref)], 'missing_value':lambda c:c+['-O'],
 'compressed':lambda c:[x+'.gz' if x==str(source) else x for x in c],
}.items():
 d=O/name;d.mkdir();q=run(change(cmd(source,d/'new.vcf')));assert q.returncode!=0 and not list(d.iterdir()),name;guards.append(name)
for name,change in {
 'late_bad_row':lambda s:s+'bad\n',
 'missing_source':lambda s:s.replace('##source=CombineGVCFs\n',''),
 'ambiguous_source':lambda s:s.replace('##source=CombineGVCFs\n','##source=CombineGVCFs\n##source=gatk-rust-native-combine-dev\n'),
 'unknown_source':lambda s:s.replace('##source=CombineGVCFs','##source=Unknown'),
 'missing_dp':lambda s:s.replace('./.:.:24:72:24:0,72,1074,72,1074,1074','./.:.:.:72:24:0,72,1074,72,1074,1074'),
 'missing_pl':lambda s:s.replace('./.:.:24:72:24:0,72,1074,72,1074,1074','./.:.:24:72:24:.'),
 'sample_order':lambda s:s.replace('\tA\tB\n','\tB\tA\n'),
}.items():
 d=O/name;d.mkdir();src=d/'bad.gvcf';altered=change(text);assert altered!=text;src.write_text(altered)
 q=run(cmd(src,d/'new.vcf'));assert q.returncode!=0 and set(d.iterdir())=={src},(name,q.stderr);guards.append(name)
for name in ['new.g.vcf','new.gvcf','new.g.vcf.gz','new.txt']:
 q=run(cmd(source,O/name));assert q.returncode!=0 and not (O/name).exists();guards.append('output_'+name)
for kind in ['hardlink','symlink','dangling']:
 d=O/kind;d.mkdir();dest=d/'alias.vcf';before=source.read_bytes()
 if kind=='hardlink':os.link(source,dest)
 else:dest.symlink_to(source if kind=='symlink' else d/'absent')
 q=run(cmd(source,dest));assert q.returncode!=0 and source.read_bytes()==before and set(d.iterdir())=={dest};guards.append(kind)
for suffix in ['.idx','.tbi','.csi']:
 d=O/('index'+suffix);d.mkdir();dest=d/'new.vcf';side=Path(str(dest)+suffix);side.write_text('existing')
 q=run(cmd(source,dest));assert q.returncode!=0 and set(d.iterdir())=={side} and side.read_text()=='existing';guards.append('sidecar'+suffix)
d=O/'write_failure';d.mkdir()
def limit():
 signal.signal(signal.SIGXFSZ,signal.SIG_IGN);resource.setrlimit(resource.RLIMIT_FSIZE,(1,1))
q=run(cmd(source,d/'new.vcf'),limit);assert q.returncode!=0 and not list(d.iterdir());guards.append('write_failure')
d=O/'race';d.mkdir();dest=d/'new.vcf';ps=[subprocess.Popen(cmd(source,dest),env={'PATH':''},cwd='/tmp',stdout=subprocess.PIPE,stderr=subprocess.PIPE) for _ in range(2)]
for p in ps:p.communicate(timeout=30)
assert sum(p.returncode==0 for p in ps)==1 and set(d.iterdir())=={dest};assert rows(dest)==m['cases'][0]['orders'][0]['original_final_rows'];guards.append('publication_race')
d=O/'extension';d.mkdir();src=d/'input.gvcf';src.write_bytes(source.read_bytes());dest=d/'new.vcf';q=run(cmd(src,dest));assert q.returncode==0 and rows(dest)==m['cases'][0]['orders'][0]['original_final_rows'];guards.append('gvcf_extension_positive')
q=run([str(B),'GenotypeGVCFs','--help']);assert q.returncode==0 and 'Usage: gatkrs GenotypeGVCFs' in q.stdout;guards.append('help')
result={'oracle':'Frozen GATK 4.7.0.0 complete data rows; no Java/BAM generation. Headers intentionally differ.','installed_binary_sha256':hashlib.sha256(B.read_bytes()).hexdigest(),'runtime_PATH':'','runtime_cwd':'/tmp','comparisons':checks,'guards':guards}
(O/'results.json').write_text(json.dumps(result,indent=2)+'\n');print('PASS',len(checks),'installed full-row comparisons;',len(guards),'contract/publication checks')
