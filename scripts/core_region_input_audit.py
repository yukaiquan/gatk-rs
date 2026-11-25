#!/usr/bin/env python3
"""Saved synthetic gVCFs; standard bcftools region extraction; no BAM/caller."""
import argparse, hashlib, json, subprocess
from pathlib import Path
import pysam, pysam.bcftools
R=Path(__file__).resolve().parents[1]
p=argparse.ArgumentParser();p.add_argument('--out',required=True,type=Path);a=p.parse_args();O=a.out.resolve()
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def rows(p):return [l for l in p.read_text().splitlines() if not l.startswith('#')]
lock=json.loads((R/'docs/original-rust-pair-baseline.json').read_text())
S=R/'tests/work/isolated-snp-gvcf-v1/balanced24/original.g.vcf';P=R/'tests/work/reference-only-bam/depth3q30/GVCF.vcf';F=R/'tests/work/nonref-likelihoods/balanced24/ref.fa';J=R/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar'
inputs=[S,P,F,J];before={str(x):sha(x) for x in inputs}
assert all(v==lock['input_sha256'][k] for k,v in before.items())
for source in [S,P]:
 for line in rows(source):
  f=line.split('\t');end=int(f[7][4:]) if f[7].startswith('END=') else int(f[1])
  if int(f[1])<=500<=end and f[4]=='<NON_REF>':
   v=dict(zip(f[8].split(':'),f[9].split(':')))
   assert int(v['DP'])>0 and int(v['GQ'])>0 and len(set(v['PL'].split(',')))>1
O.mkdir(parents=True,exist_ok=False)
from pysam.version import __bcftools_version__
version=__bcftools_version__
extracted=[]; extraction=[]
for i,source in enumerate([S,P]):
 z=O/f'source{i}.g.vcf.gz';pysam.tabix_compress(str(source),str(z),force=False);pysam.tabix_index(str(z),preset='vcf',force=False)
 dest=O/f'extracted{i}.gvcf';args=['-r','chr1:450-550','-Ov','-o',str(dest),str(z)]
 pysam.bcftools.view(*args,catch_stdout=False)
 source_records={tuple(l.split('\t')[:5]):l for l in rows(source)}
 assert all(tuple(l.split('\t')[:5]) in source_records for l in rows(dest))
 for line in rows(dest):
  f=line.split('\t')
  if f[4]=='<NON_REF>':
   v=dict(zip(f[8].split(':'),f[9].split(':')));assert int(v['DP'])>0 and int(v['GQ'])>0 and len(set(v['PL'].split(',')))>1
 extraction.append({'args':args,'rows':rows(dest),'sha256':sha(dest),'bcftools_reserialized_rows':[{'before':source_records[tuple(l.split('\t')[:5])],'after':l} for l in rows(dest) if l!=source_records[tuple(l.split('\t')[:5])]],'added_headers':[l for l in dest.read_text().splitlines() if l.startswith('##') and l not in source.read_text().splitlines()]});extracted.append(dest)
B=R/'target/debug/gatkrs'
def run(command,log):
 q=subprocess.run(list(map(str,command)),capture_output=True,text=True,timeout=180,env={'PATH':''} if command[0]==B else None)
 (O/log).write_text(q.stdout+q.stderr)
 return {'command':list(map(str,command)),'exit':q.returncode,'stderr':q.stderr,'log_sha256':sha(O/log)}
base=['java','-XX:-UsePerfData','-Xmx512m','-jar',J];cases=[]
for name,ordered in [('SR',extracted),('RS',extracted[::-1])]:
 merged=O/f'{name}.original.g.vcf';final=O/f'{name}.original.vcf'
 args=['-R',F,'-V',ordered[0],'-V',ordered[1],'-O',merged,'--create-output-variant-index','false']
 m=run(base+['CombineGVCFs']+args,name+'.combine.log');assert m['exit']==0,m['stderr']
 g=run(base+['GenotypeGVCFs','-R',F,'-V',merged,'-O',final,'--create-output-variant-index','false'],name+'.genotype.log');assert g['exit']==0,g['stderr']
 out=O/f'{name}.rust.g.vcf';r=run([B,'CombineGVCFs','--rust-experimental','true','-R',F,'-V',ordered[0],'-V',ordered[1],'-O',out,'--create-output-variant-index','false'],name+'.rust-combine.log')
 gout=O/f'{name}.rust.vcf';gr=run([B,'GenotypeGVCFs','--rust-experimental','true','-R',F,'-V',merged,'-O',gout,'--create-output-variant-index','false'],name+'.rust-genotype.log')
 assert r['exit']==0 or not out.exists();assert gr['exit']==0 or not gout.exists()
 if r['exit']==0:assert rows(out)==rows(merged)
 if gr['exit']==0:assert rows(gout)==rows(final)
 for item in [m,g]:item.pop('stderr')
 cases.append({'order':name,'original_combine':m,'original_genotype':g,'merged_rows':rows(merged),'final_rows':rows(final),'rust_combine':r,'rust_genotype':gr})
indexed=[]
for name in ['SR','RS']:
 out=O/f'{name}.indexed.vcf'
 q=run([B,'GenotypeGVCFs','--rust-experimental','true','--rust-indexed-reference','true','-R',F,'-V',O/f'{name}.original.g.vcf','-O',out,'--create-output-variant-index','false'],name+'.indexed.log')
 assert q['exit']!=0 and not out.exists()
 q['no_output']=True;indexed.append(q)
assert cases[0]['merged_rows']==cases[1]['merged_rows']
assert cases[0]['final_rows']==cases[1]['final_rows']
assert cases[0]['final_rows']==next(c['final_rows'] for c in lock['cases'] if c['case']=='depth3q30')
assert before=={str(x):sha(x) for x in inputs}
result={'pysam':pysam.__version__,'bundled_bcftools':version,'region':'chr1:450-550','input_hashes':before,'extraction':extraction,'cases':cases,'unchanged_inputs':True,'new_BAM_or_caller':False,'production_changes':False,'order_invariance':True,'existing_indexed_genotype_probe':indexed}
(O/'results.json').write_text(json.dumps(result,indent=2)+'\n')
print([(x['order'],x['rust_combine']['exit'],x['rust_genotype']['exit']) for x in cases])
