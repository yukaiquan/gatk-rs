#!/usr/bin/env python3
"""Frozen synthetic file-only CombineGVCFs CLI audit; never invokes BAM callers or Java."""
import argparse, hashlib, json, resource, signal, subprocess
from pathlib import Path
R=Path(__file__).resolve().parents[1]
p=argparse.ArgumentParser(description=__doc__);p.add_argument('--out',required=True,type=Path);a=p.parse_args()
O=a.out.resolve();O.mkdir(parents=True,exist_ok=False)
B=R/'target/debug/gatkrs';J=R/'target/debug/examples/merged_genotype_dev'
ref=R/'tests/work/core-acceptance-native/ref.fa'
m=json.loads((R/'docs/core-gvcf-acceptance.json').read_text());checks=[];guards=[]
def rows(p):return [x for x in p.read_text().splitlines() if not x.startswith('#')]
def cmd(inputs,dest):return list(map(str,[B,'CombineGVCFs','--rust-experimental','true','-R',ref,'-V',inputs[0],'-V',inputs[1],'-O',dest,'--create-output-variant-index','false']))
def run(c,pre=None):return subprocess.run(c,env={'PATH':''},capture_output=True,text=True,timeout=30,preexec_fn=pre)
for case in m['cases']:
 inputs=[Path(x) for x in case['untouched_original_input_hashes']]
 for path,sha in case['untouched_original_input_hashes'].items():assert hashlib.sha256(Path(path).read_bytes()).hexdigest()==sha
 for order in case['orders']:
  label=''.join(map(str,order['order']));d=O/(case['case']+label);d.mkdir()
  paths=[inputs[int(i)] for i in order['order']]
  dest=d/'merged.g.vcf';c=cmd(paths,dest);q=run(c)
  assert q.returncode==0,(case['case'],q.stderr)
  assert rows(dest)==order['original_merged_rows']
  final=d/'final.vcf';q=run(list(map(str,[J,'rust',ref,dest,final])))
  assert q.returncode==0,q.stderr
  assert rows(final)==order['original_final_rows']
  before=dest.read_bytes();q=run(c);assert q.returncode!=0 and dest.read_bytes()==before
  assert set(d.iterdir())=={dest,final}
  checks.append({'case':case['case'],'order':label,'merged_rows':len(rows(dest)),'final_rows':len(rows(final)),'entire_data_rows_exact':True,'no_overwrite':True})
inputs=[R/'tests/work/core-acceptance-native'/f'{x}.g.vcf' for x in 'AB']
# Output extension alias, without modifying source bytes.
alias=O/'alias';alias.mkdir();ap=[]
for i in range(2):
 path=alias/f'{i}.gvcf';path.write_bytes(inputs[i].read_bytes());ap.append(path)
q=run(cmd(ap,alias/'out.gvcf'));assert q.returncode==0,q.stderr
assert rows(alias/'out.gvcf')==m['cases'][0]['orders'][0]['original_merged_rows']
guards.append('gvcf_extension_positive')
for name,change in {
 'missing_opt_in':lambda c:c[:2]+c[4:],
 'false_opt_in':lambda c:[*c[:3],'false',*c[4:]],
 'missing_no_index':lambda c:c[:-2],
 'enable_index':lambda c:c[:-1]+['true'],
 'unknown':lambda c:c+['--unknown','true'],
 'third_input':lambda c:c+['-V',str(inputs[0])],
 'duplicate_reference':lambda c:c+['-R',str(ref)],
 'duplicate_opt_in':lambda c:c+['--rust-experimental','true'],
 'missing_value':lambda c:c+['-R'],
 'wrong_input_suffix':lambda c:[x+'.gz' if x==str(inputs[0]) else x for x in c],
 'duplicate_sample':lambda c:[str(inputs[0]) if x==str(inputs[1]) else x for x in c],
}.items():
 d=O/name;d.mkdir();dest=d/'new.g.vcf';q=run(change(cmd(inputs,dest)))
 assert q.returncode!=0 and not list(d.iterdir()),(name,q.stderr)
 guards.append(name)
for name,mutate in {
 'late_bad_row':lambda s:s+'broken\n',
 'two_events':lambda s:s+next(x for x in s.splitlines() if not x.startswith('#') and ',<NON_REF>' in x)+'\n',
 'wrong_header':lambda s:s.replace('Version="4.7.0.0"','Version="4.6.0.0"'),
}.items():
 d=O/name;d.mkdir();bad=d/'bad.g.vcf';bad.write_text(mutate(inputs[0].read_text()));dest=d/'new.g.vcf'
 q=run(cmd([bad,inputs[1]],dest));assert q.returncode!=0 and set(d.iterdir())=={bad},(name,q.stderr)
 guards.append(name)
for suffix in ['.idx','.tbi','.csi']:
 d=O/('sidecar'+suffix);d.mkdir();dest=d/'new.g.vcf';side=Path(str(dest)+suffix);side.write_text('existing\n')
 q=run(cmd(inputs,dest));assert q.returncode!=0 and side.read_text()=='existing\n' and set(d.iterdir())=={side}
 guards.append('existing'+suffix)
d=O/'failure';d.mkdir();dest=d/'new.g.vcf'
def limit():
 signal.signal(signal.SIGXFSZ,signal.SIG_IGN);resource.setrlimit(resource.RLIMIT_FSIZE,(1,1))
q=run(cmd(inputs,dest),limit);assert q.returncode!=0 and not list(d.iterdir()),q.stderr
guards.append('write_failure_clean')
d=O/'race';d.mkdir();dest=d/'new.g.vcf';c=cmd(inputs,dest)
ps=[subprocess.Popen(c,env={'PATH':''},stdout=subprocess.PIPE,stderr=subprocess.PIPE) for _ in range(2)]
for p in ps:p.communicate(timeout=30)
assert sum(p.returncode==0 for p in ps)==1 and set(d.iterdir())=={dest}
assert rows(dest)==m['cases'][0]['orders'][0]['original_merged_rows'];guards.append('publication_race')
q=run(cmd(inputs,inputs[0]));assert q.returncode!=0;guards.append('same_source_output')
for path,sha in m['cases'][0]['untouched_original_input_hashes'].items():assert hashlib.sha256(Path(path).read_bytes()).hexdigest()==sha
result={'oracle':'Frozen GATK 4.7.0.0 full merged/final data rows, no Java rerun; headers differ truthfully.', 'runtime_PATH':'','comparisons':checks,'guards':guards}
(O/'results.json').write_text(json.dumps(result,indent=2)+'\n');print('PASS',len(checks),'merge-to-genotype complete-row comparisons;',len(guards),'contract/publication checks')
