#!/usr/bin/env python3
"""Installed CLI audit using only the approved positive-depth region fixture."""
import argparse, hashlib, json, pathlib, subprocess
R=pathlib.Path(__file__).resolve().parents[1]
p=argparse.ArgumentParser();p.add_argument('--binary',required=True);p.add_argument('--out',required=True);a=p.parse_args()
B=pathlib.Path(a.binary).resolve();O=pathlib.Path(a.out).resolve();O.mkdir(parents=True,exist_ok=False)
F=R/'tests/work/nonref-likelihoods/balanced24/ref.fa';D=R/'tests/work/core-region-input-v3';S=[D/f'extracted{i}.gvcf' for i in range(2)]
E=json.loads((R/'docs/core-region-input-results.json').read_text());sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
assert sha(F)==E['input_hashes'][str(F)]
for i,s in enumerate(S):
 assert sha(s)==E['extraction'][i]['sha256']
 for l in s.read_text().splitlines():
  if l.startswith('#'):continue
  f=l.split('\t');v=dict(zip(f[8].split(':'),f[9].split(':')));assert int(v['DP'])>0
base=[str(B),'RustRegionBatch','--rust-experimental','true','-R',str(F)]
def run(args,code):
 q=subprocess.run(args,cwd='/tmp',env={'PATH':''},text=True,capture_output=True);assert q.returncode==code,(q.returncode,q.stdout,q.stderr);return q
checks=[]
def manifest(name,rows):
 p=O/(name+'.tsv');p.write_text('first\tsecond\toutput\n'+''.join('\t'.join(map(str,r))+'\n' for r in rows));return p
def verify(dest,order):
 e=next(x for x in E['cases'] if x['order']==order)
 assert sorted(x.name for x in dest.iterdir())==['final.vcf','merged.g.vcf']
 for filename,key in [('merged.g.vcf','merged_rows'),('final.vcf','final_rows')]:
  f=dest/filename;assert [x for x in f.read_text().splitlines() if not x.startswith('#')]==e[key];checks.append({'file':str(f.relative_to(O)),'sha256':sha(f)})
broken=O/'broken.gvcf';broken.write_text(S[0].read_text()+'broken\n')
dirs=[O/f'mixed{i}' for i in range(6)];dirs[4].mkdir();(dirs[4]/'sentinel').write_text('keep')
rows=[(broken if i==2 else S[i%2],S[1-i%2],dirs[i]) for i in range(6)]
q=run(base+['--manifest',str(manifest('mixed',rows))],2)
assert 'requests=6 success=4 failed=2 audits=1 computations=8 bytes=1845' in q.stdout,q.stdout
for i in [0,1,3,5]:verify(dirs[i],'SR' if i%2==0 else 'RS')
assert not dirs[2].exists() and (dirs[4]/'sentinel').read_text()=='keep'
rows=[(S[i%2],S[1-i%2],O/f'many{i}') for i in range(32)]
q=run(base+['--manifest',str(manifest('many',rows))],0)
assert 'requests=32 success=32 failed=0 audits=1 computations=64 bytes=1845' in q.stdout
for i in range(32):verify(O/f'many{i}','SR' if i%2==0 else 'RS')
rejects=[]
def reject(name,rows):
 q=run(base+['--manifest',str(manifest(name,rows))],1);assert 'audits=' not in q.stdout;rejects.append(name)
reject('empty',[]);reject('too_many',[(S[0],S[1],O/f'over{i}') for i in range(33)])
reject('duplicate_output',[(S[0],S[1],O/'unused')]*2)
reject('same_input',[(S[0],S[0],O/'unused')]);reject('relative',[(pathlib.Path('relative.gvcf'),S[1],O/'unused')])
reject('extra_field',[(S[0],S[1],O/'unused','unknown')])
reject('dot_path',[(str(S[0].parent)+'/./'+S[0].name,S[1],O/'unused')])
alias=O/'alias.gvcf';alias.symlink_to(S[0]);reject('symlink',[(alias,S[1],O/'unused')])
import os
hard=O/'hard.gvcf';os.link(S[0],hard);reject('hardlink_pair',[(S[0],hard,O/'unused')])
f=manifest('unknown_header',[(S[0],S[1],O/'unused')]);f.write_text(f.read_text().replace('first\t','unknown\t',1));run(base+['--manifest',str(f)],1);rejects.append('unknown_header')
f=O/'oversize.tsv';f.write_text('x'*65537);run(base+['--manifest',str(f)],1);rejects.append('oversize')
run(base+['--manifest',str(O/'many.tsv'),'--unknown','true'],1);rejects.append('unknown_option')
run(base+['--manifest',str(O/'many.tsv'),'-R',str(F)],1);rejects.append('duplicate_option')
q=run(base+['--manifest',str(O/'many.tsv')],2);assert 'success=0 failed=32 audits=1 computations=0' in q.stdout
race=manifest('race',[(S[0],S[1],O/'race-result')])
procs=[subprocess.Popen(base+['--manifest',str(race)],cwd='/tmp',env={'PATH':''},text=True,stdout=subprocess.PIPE,stderr=subprocess.PIPE) for _ in range(2)]
for proc in procs:proc.communicate()
assert sorted(proc.returncode for proc in procs)==[0,2]
verify(O/'race-result','SR')
assert not (O/'unused').exists() and not list(O.glob('.gatk-region-batch-*'))
assert 'not an upstream GATK command' in run([str(B),'RustRegionBatch','--help'],0).stdout
report=dict(successful_requests=37,full_record_comparisons=len(checks),mixed_exit=2,all_success_exit=0,invalid_manifest_exit=1,full_audits_per_invocation=1,audited_bytes=1845,guards=rejects+['existing outputs preserved','late malformed input isolated','no staging residue','concurrent publication: exactly one winner'],checks=checks,runtime_PATH='',scope='One approved positive-depth single-SNP fixture, repeated and reversed; not distinct variants or production validation.')
(O/'results.json').write_text(json.dumps(report,indent=2)+'\n');print('PASS 37 successful installed requests / 74 complete file comparisons; mixed failure and strict manifest guards')
