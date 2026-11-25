#!/usr/bin/env python3
"""Frozen single-window native Combine to Genotype; no Java/caller/BAM."""
import argparse,hashlib,json,subprocess
from pathlib import Path
R=Path(__file__).resolve().parents[1];p=argparse.ArgumentParser();p.add_argument('--out',type=Path,required=True);a=p.parse_args();O=a.out.resolve();O.mkdir(parents=True,exist_ok=False)
B=R/'target/debug/gatkrs';F=R/'tests/work/nonref-likelihoods/balanced24/ref.fa';D=R/'tests/work/core-region-input-v3';oracle=json.loads((R/'docs/core-region-input-results.json').read_text());sources=[D/f'extracted{i}.gvcf' for i in range(2)]
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def rows(p):return [l for l in p.read_text().splitlines() if not l.startswith('#')]
assert sha(F)==oracle['input_hashes'][str(F)]
for i,s in enumerate(sources):assert sha(s)==oracle['extraction'][i]['sha256']
hashes={str(p):sha(p) for p in [F,*sources]}
def merge(inputs,out,region=True):return list(map(str,[B,'CombineGVCFs','--rust-experimental','true','-R',F,'-V',inputs[0],'-V',inputs[1],'-O',out,'--create-output-variant-index','false']))+(['--rust-region-input','true'] if region else [])
def run(c):return subprocess.run(c,capture_output=True,text=True,env={'PATH':''},timeout=30)
checks=[];guards=[]
for order,inputs in [('SR',sources),('RS',sources[::-1])]:
 out=O/f'{order}.g.vcf';q=run(merge(inputs,out));assert q.returncode==0,q.stderr
 expected=next(c for c in oracle['cases'] if c['order']==order);assert rows(out)==expected['merged_rows'],(rows(out),expected['merged_rows'])
 assert '##source=gatk-rust-native-combine-dev' in out.read_text()
 final=O/f'{order}.vcf';q=run(list(map(str,[B,'GenotypeGVCFs','--rust-experimental','true','--rust-indexed-reference','true','-R',F,'-V',out,'-O',final,'--create-output-variant-index','false'])));assert q.returncode==0,q.stderr;assert rows(final)==expected['final_rows']
 checks.append({'order':order,'merged_rows':rows(out),'final_rows':rows(final),'merged_sha256':sha(out)})
 before=out.read_bytes();q=run(merge(inputs,out));assert q.returncode!=0 and out.read_bytes()==before;guards.append('overwrite-'+order)
 absent=O/f'{order}.default.g.vcf';q=run(merge(inputs,absent,False));assert q.returncode!=0 and not absent.exists();guards.append('default-'+order)
text=sources[0].read_text();ls=text.splitlines();header=[l for l in ls if l.startswith('#')];data=[l for l in ls if not l.startswith('#')]
mutations={'unknown':text.replace('#CHROM','##unknown=x\n#CHROM'),'version':text.replace('1.21 (pysam)+htslib-1.21','1.22'),'different_region':text.replace('chr1:450-550','chr1:451-550'),'multiple_regions':text.replace('chr1:450-550','chr1:450-550,chr1:600-650'),'late_error':text+'broken\n','hole':'\n'.join(header+data[1:])+'\n','extra_snp':text+data[1]+'\n'}
for name,value in mutations.items():
 d=O/name;d.mkdir();source=d/'input.gvcf';source.write_text(value);out=d/'new.g.vcf';q=run(merge([source,sources[1]],out));assert q.returncode!=0 and set(d.iterdir())=={source},(name,q.stderr);guards.append({'name':name,'error':q.stderr.strip()})
# Reject positive-profile violations without changing the success fixtures.
for name,value in [('zero','0/0:0:0:0:0,0,0'),('flat','0/0:3:0:3:0,0,0')]:
 d=O/name;d.mkdir();source=d/'input.gvcf';ls=sources[1].read_text().splitlines();f=ls[-1].split('\t');f[9]=value;ls[-1]='\t'.join(f);source.write_text('\n'.join(ls)+'\n');out=d/'new.g.vcf';q=run(merge([sources[0],source],out));assert q.returncode!=0 and not out.exists();guards.append({'name':name,'error':q.stderr.strip()})
for suffix in ['.tbi','.csi','.idx']:
 out=O/('sidecar'+suffix+'.g.vcf');side=Path(str(out)+suffix);side.write_text('sentinel');q=run(merge(sources,out));assert q.returncode!=0 and not out.exists() and side.read_text()=='sentinel';guards.append('sidecar'+suffix)
out=O/'race.g.vcf';jobs=[subprocess.Popen(merge(sources,out),stdout=subprocess.PIPE,stderr=subprocess.PIPE,env={'PATH':''}) for _ in range(2)]
for job in jobs:job.communicate(timeout=30)
assert sorted(j.returncode for j in jobs)==[0,2] and rows(out)==checks[0]['merged_rows'];guards.append('race')
out=O/'absent'/'new.g.vcf';q=run(merge(sources,out));assert q.returncode!=0 and not out.exists();guards.append('missing_parent')
out=O/'csi-option.g.vcf';q=run(merge(sources,out)+['--rust-index-format','CSI']);assert q.returncode!=0 and not out.exists();guards.append('unsupported_csi_combination')
assert hashes=={p:sha(Path(p)) for p in hashes}
(O/'results.json').write_text(json.dumps({'checks':checks,'guards':guards,'input_hashes':hashes,'oracle':'core-region-input-results.json','new_BAM_or_oracle':False},indent=2)+'\n');print('PASS',len(checks),'complete merge/final comparisons;',len(guards),'guards')
