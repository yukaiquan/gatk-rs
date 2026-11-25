#!/usr/bin/env python3
"""Pinned original Combine/Genotype only, immutable saved synthetic gVCF pairs."""
import argparse,hashlib,json,subprocess
from pathlib import Path
R=Path(__file__).resolve().parents[1]
p=argparse.ArgumentParser(description=__doc__);p.add_argument('--out',required=True,type=Path);a=p.parse_args();O=a.out.resolve()
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def rows(p):return [l for l in p.read_text().splitlines() if not l.startswith('#')]
def samples(p):return next(l.split('\t')[9:] for l in p.read_text().splitlines() if l.startswith('#CHROM'))
J=R/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar';pin=json.loads((R/'docs/upstream-lock.json').read_text())['local_jar_sha256'];assert sha(J)==pin
S=R/'tests/work/isolated-snp-gvcf-v1/balanced24/original.g.vcf';F=R/'tests/work/nonref-likelihoods/balanced24/ref.fa'
sm=next(c for c in json.loads((R/'docs/isolated-snp-gvcf-results.json').read_text())['native'] if c['case']=='balanced24');assert rows(S)==sm['original_gvcf_rows'];assert sha(F)==sm['input_hashes'][str(F)]
refs=json.loads((R/'docs/reference-only-bam-results.json').read_text())['comparisons'];prepared=[]
for name,depth in [('depth1q20',1),('depth3q30',3),('tail8',8)]:
 P=R/'tests/work/reference-only-bam'/name/'GVCF.vcf';m=next(c for c in refs if c['case']==name and c['mode']=='blocks');assert rows(P)==m['rows'];assert m['input_hashes']['ref.fa']==sha(F)
 assert samples(S)==['sample'] and samples(P)==['REF']
 cover=[]
 for line in rows(P):
  f=line.split('\t');end=int(f[7].split('END=')[1])
  if int(f[1])<=500<=end:cover.append(line)
 assert len(cover)==1
 f=cover[0].split('\t');v=dict(zip(f[8].split(':'),f[9].split(':')))
 assert int(f[1])<500<int(f[7].split('END=')[1]) and int(v['DP'])==depth and int(v['MIN_DP'])==depth and int(v['GQ'])>0
 assert len(set(v['PL'].split(',')))>1, 'excluded flat evidence'
 prepared.append((name,depth,P,cover[0]))
# All input and exclusion checks finish before any original command is run.
originals={str(p):sha(p) for p in [S,F,J]+[c[2] for c in prepared]}
O.mkdir(parents=True,exist_ok=False);results=[]
def java(tool,args,d):
 assert tool in ['CombineGVCFs','GenotypeGVCFs']
 command=['java','-XX:-UsePerfData','-Xmx512m','-jar',str(J),tool,*map(str,args)]
 q=subprocess.run(command,capture_output=True,text=True,timeout=180)
 (d/(tool+'.log')).write_text(q.stdout+q.stderr)
 if q.returncode!=0:raise RuntimeError((tool,q.returncode,q.stderr[-3000:]))
 return {'command':command,'exit':q.returncode,'log_sha256':sha(d/(tool+'.log'))}
for name,depth,P,cover in prepared:
 previous=None
 for order,inputs in [('SR',[S,P]),('RS',[P,S])]:
  d=O/(name+'-'+order);d.mkdir();merged=d/'merged.g.vcf';final=d/'final.vcf'
  merge=java('CombineGVCFs',['-R',F,'-V',inputs[0],'-V',inputs[1],'-O',merged],d)
  genotype=java('GenotypeGVCFs',['-R',F,'-V',merged,'-O',final],d)
  assert samples(merged)==samples(final)==['REF','sample']
  merged_rows=rows(merged);final_rows=rows(final);assert len(final_rows)==1
  f=final_rows[0].split('\t');assert f[0:2]==['chr1','500'] and f[3:5]==['T','A']
  values=[dict(zip(f[8].split(':'),s.split(':'))) for s in f[9:]]
  assert values[0]['GT']=='0/0' and values[1]['GT']=='0/1'
  assert int(values[0]['DP'])==depth and int(values[1]['DP'])==24
  assert values[0]['AD']==f'{depth},0' and values[1]['AD']=='12,12'
  assert all(len(s['PL'].split(','))==3 for s in values)
  info=dict(t.split('=',1) for t in f[7].split(';'));assert info['AC']=='1' and info['AN']=='4' and info['AF']=='0.250'
  state=(merged_rows,final_rows)
  if previous is not None:assert state==previous
  previous=state
  results.append({'case':name,'order':order,'reference_evidence_at_snp':cover,'input_sha256':{str(x):sha(x) for x in inputs},'merge':merge,'genotype':genotype,'merged_file_sha256':sha(merged),'final_file_sha256':sha(final),'samples':['REF','sample'],'merged_rows':merged_rows,'final_rows':final_rows,'parsed_genotypes':dict(zip(['REF','sample'],values)),'parsed_info':info})
  print(name,order,'complete',flush=True)
assert all(sha(Path(p))==h for p,h in originals.items())
(O/'results.json').write_text(json.dumps({'jar_sha256':pin,'input_sha256':originals,'cases':results,'order_invariance':True,'unchanged_inputs':True,'only_original_tools':['CombineGVCFs','GenotypeGVCFs'],'new_BAM':False,'rust_implementation_changed':False},indent=2)+'\n')
print('PASS 3 pairs x 2 orders; original baseline only')
