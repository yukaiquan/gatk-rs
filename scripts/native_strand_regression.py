#!/usr/bin/env python3
"""Saved positive-depth single-site files only; no new biological fixtures."""
import argparse,pathlib,json,hashlib,subprocess
p=argparse.ArgumentParser();p.add_argument('--bin',required=True);p.add_argument('--out',required=True);a=p.parse_args();R=pathlib.Path(__file__).resolve().parents[1];O=pathlib.Path(a.out).resolve();O.mkdir(parents=True,exist_ok=False);B=pathlib.Path(a.bin).resolve()
load=lambda p:json.loads(p.read_text());rows=lambda p:[l for l in p.read_text().splitlines() if not l.startswith('#')];sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest();checks=[];skipped=[]
def check(label,ref,source,expected,options,expected_merged):
 assert rows(source)==expected_merged
 # Do not exercise zero-depth reference blocks in this task; do not edit them away.
 for line in rows(source):
  f=line.split('\t');fmt=f[8].split(':')
  if 'DP' in fmt:
   for s in f[9:]:
    v=s.split(':');i=fmt.index('DP')
    if len(v)>i and v[i]=='0':skipped.append(dict(case=label,reason='retained input contains zero-depth reference evidence; not executed'));return
 out=O/(label+'.vcf');cmd=list(map(str,[B,'GenotypeGVCFs','--rust-experimental','true','-R',ref,'-V',source,'-O',out,'--create-output-variant-index','false',*options]));q=subprocess.run(cmd,env={'PATH':''},cwd='/tmp',capture_output=True,text=True,timeout=30);assert q.returncode==0,(label,q.stderr);assert rows(out)==expected,(label,rows(out),expected)
 before=out.read_bytes();again=subprocess.run(cmd,env={'PATH':''},cwd='/tmp',capture_output=True,text=True,timeout=30);assert again.returncode!=0 and out.read_bytes()==before
 checks.append(dict(case=label,argv=cmd,input_sha256=sha(source),reference_sha256=sha(ref),final_rows=rows(out),no_overwrite=True))
m=load(R/'docs/core-region-input-results.json');ref=R/'tests/work/nonref-likelihoods/balanced24/ref.fa';assert sha(ref)==m['input_hashes'][str(ref)]
for c in m['cases']:check('region-'+c['order'],ref,R/'tests/work/core-region-input-v3'/(c['order']+'.original.g.vcf'),c['final_rows'],['--rust-indexed-reference','true'],c['merged_rows'])
m=load(R/'docs/combine-three-cli-results.json')
for c in m['checks']:
 ref=R/'tests/work/three-native'/c['case']/'ref.fa';assert sha(ref)==m['input_hashes'][str(ref)];check('three-'+c['case']+'-'+c['order'],ref,R/'tests/work/three-native-verify'/c['case']/(c['order']+'.original.g.vcf'),c['internal_final_rows'],['--rust-three-sample','true'],c['merged_rows'])
m=load(R/'tests/work/cohort-native-final/verification.json')
for c in m['cases']:
 ref=R/'tests/work/cohort-native'/c['case']/'ref.fa';assert sha(ref)==c['hashes']['ref.fa']
 for x in c['results']:check(c['case']+'-'+x['order'],ref,R/'tests/work/cohort-native-final'/c['case']/(x['order']+'.original.g.vcf'),x['final_rows'],['--rust-cohort-size',str(len(c['samples']))],x['intermediate_rows'])
for mf,names,flag in [('simple-indel-verification.json',['insertion_single','insertion_dual'],'--rust-single-insertion'),('simple-deletion-verification.json',['deletion_single'],'--rust-single-deletion')]:
 for c in load(R/'native-gvcf-oracle'/mf)['cases']:
  if c['case'] not in names:continue
  d=R/'tests/work/simple-indel'/c['case'];src=d/'original.g.vcf';assert sha(src)==c['hashes']['original.g.vcf'];assert sha(d/'ref.fa')==c['hashes']['ref.fa'];x=c['results'][0]
  check(c['case'],d/'ref.fa',src,x.get('original_final',x.get('final_rows')),[flag,'true'],x.get('original_intermediate',x.get('intermediate_rows')))
(O/'results.json').write_text(json.dumps(dict(checks=checks,skipped=skipped,scope='no rewriting excluded input; no zero-depth file execution'),indent=2)+'\n');print('PASS',len(checks),'full-row installed checks;',len(skipped),'out-of-task files skipped')
