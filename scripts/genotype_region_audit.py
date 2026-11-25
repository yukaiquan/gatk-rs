#!/usr/bin/env python3
"""Frozen region oracle regression; no extraction, Java, BAM or caller execution."""
import argparse,hashlib,json,subprocess
from pathlib import Path
R=Path(__file__).resolve().parents[1];p=argparse.ArgumentParser();p.add_argument('--out',type=Path,required=True);a=p.parse_args();O=a.out.resolve();O.mkdir(parents=True,exist_ok=False)
B=R/'target/debug/gatkrs';F=R/'tests/work/nonref-likelihoods/balanced24/ref.fa';saved=R/'tests/work/core-region-input-v3';oracle=json.loads((R/'docs/core-region-input-results.json').read_text())
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def rows(p):return [l for l in p.read_text().splitlines() if not l.startswith('#')]
assert sha(F)==oracle['input_hashes'][str(F)]
def cmd(source,out,indexed=True):return list(map(str,[B,'GenotypeGVCFs','--rust-experimental','true','-R',F,'-V',source,'-O',out,'--create-output-variant-index','false']))+(['--rust-indexed-reference','true'] if indexed else [])
def run(c):return subprocess.run(c,capture_output=True,text=True,env={'PATH':''},timeout=30)
checks=[];guards=[];hashes={str(F):sha(F)}
for c in oracle['cases']:
 source=saved/(c['order']+'.original.g.vcf');hashes[str(source)]=sha(source);assert rows(source)==c['merged_rows'];out=O/(c['order']+'.vcf');q=run(cmd(source,out));assert q.returncode==0,q.stderr;assert rows(out)==c['final_rows'];checks.append({'order':c['order'],'input_sha256':sha(source),'final_rows':rows(out)})
 before=out.read_bytes();q=run(cmd(source,out));assert q.returncode!=0 and out.read_bytes()==before;guards.append('overwrite-'+c['order'])
 out=O/(c['order']+'.default.vcf');q=run(cmd(source,out,False));assert q.returncode!=0 and not out.exists();guards.append('default-'+c['order'])
text=(saved/'SR.original.g.vcf').read_text();lines=text.splitlines();header=[l for l in lines if l.startswith('#')];data=[l for l in lines if not l.startswith('#')]
mutations={
 'unknown_metadata':text.replace('#CHROM','##unknown=value\n#CHROM'),
 'wrong_pass':text.replace('All filters passed','Other filters'),
 'wrong_version':text.replace('1.21 (pysam)+htslib-1.21','1.22'),
 'missing_command':'\n'.join(l for l in lines if not l.startswith('##bcftools_viewCommand='))+'\n',
 'duplicate_command':text.replace('#CHROM',next(l for l in lines if l.startswith('##bcftools_viewCommand='))+'\n#CHROM'),
 'wrong_region':text.replace('chr1:450-550','chr1:501-550'),
 'multi_region':text.replace('chr1:450-550','chr1:450-550,chr1:600-650'),
 'late_bad_record':text+'broken\n',
}
for name,row,col,value in [('outer_zero',0,10,'./.:0:0:0:0,0,0'),('site_missing',2,9,'./.'),('internal_missing',1,10,'./.'),('wrong_missing_sample',0,9,'./.'),('outer_flat',4,9,'./.:3:0:3:0,0,0')]:
 altered=data.copy();f=altered[row].split('\t');f[col]=value;altered[row]='\t'.join(f);mutations[name]='\n'.join(header+altered)+'\n'
for name,value in mutations.items():
 d=O/name;d.mkdir();source=d/'input.g.vcf';source.write_text(value);out=d/'new.vcf';q=run(cmd(source,out));assert q.returncode!=0 and set(d.iterdir())=={source},(name,q.stderr);guards.append({'name':name,'error':q.stderr.strip()})
assert hashes=={p:sha(Path(p)) for p in hashes}
result={'checks':checks,'guards':guards,'input_hashes':hashes,'frozen_oracle':'core-region-input-results.json','new_oracle_or_BAM':False,'scope':'indexed original producer, pinned bcftools single-window five-row profile; default and Combine unchanged'}
(O/'results.json').write_text(json.dumps(result,indent=2)+'\n');print('PASS',len(checks),'complete final rows;',len(guards),'guards')
