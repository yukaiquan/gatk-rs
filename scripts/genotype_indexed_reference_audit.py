#!/usr/bin/env python3
"""Synthetic coordinate diagnostics, not untouched HaplotypeCaller output; no BAM/caller."""
import argparse,hashlib,json,subprocess,shutil
from pathlib import Path
import pysam
R=Path(__file__).resolve().parents[1];p=argparse.ArgumentParser();p.add_argument('--out',required=True,type=Path);a=p.parse_args();O=a.out.resolve();O.mkdir(parents=True,exist_ok=False);B=R/'target/debug/gatkrs'
jar=R/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar';lock=json.loads((R/'docs/original-rust-pair-baseline.json').read_text());assert hashlib.sha256(jar.read_bytes()).hexdigest()==lock['jar_sha256'];J=['java','-XX:-UsePerfData','-Xmx512m','-jar',str(jar)]
ref0=R/'tests/work/nonref-likelihoods/balanced24/ref.fa';seq=''.join(ref0.read_text().splitlines()[1:]);sources=[R/'tests/work/isolated-snp-gvcf-v1/balanced24/original.g.vcf',R/'tests/work/reference-only-bam/depth3q30/GVCF.vcf']
def rows(p):return [l for l in p.read_text().splitlines() if not l.startswith('#')]
def native(ref,merged,out,extra=True):return list(map(str,[B,'GenotypeGVCFs','--rust-experimental','true','-R',ref,'-V',merged,'-O',out,'--create-output-variant-index','false']))+(['--rust-indexed-reference','true'] if extra else [])
def run(c):return subprocess.run(c,capture_output=True,text=True,timeout=60,env={'PATH':''} if c[0]==str(B) else None)
checks=[];guards=[]
for offset,length in [(0,6000),(4000,6000),(8200,10000)]:
 d=O/f'o{offset}';d.mkdir();ref=d/'ref.fa';bases='A'*offset+seq+'A'*(length-offset-len(seq));ref.write_text('>chr1\n'+'\n'.join(bases[i:i+60] for i in range(0,len(bases),60))+'\n');pysam.faidx(str(ref));ref.with_suffix('.dict').write_text(f'@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:{length}\tM5:{hashlib.md5(bases.encode()).hexdigest()}\n')
 paths=[]
 for i,src in enumerate(sources):
  lines=[]
  for l in src.read_text().splitlines():
   if l.startswith('##contig='):l=l.replace('length=1600',f'length={length}')
   elif not l.startswith('#'):
    f=l.split('\t');f[1]=str(int(f[1])+offset);f[7]=';'.join('END='+str(int(x[4:])+offset) if x.startswith('END=') else x for x in f[7].split(';'));l='\t'.join(f)
   lines.append(l)
  path=d/f'derived{i}.g.vcf';path.write_text('\n'.join(lines)+'\n');paths.append(path)
 merged=d/'original-merged.g.vcf';c=J+['CombineGVCFs','-R',str(ref),'-V',str(paths[0]),'-V',str(paths[1]),'-O',str(merged)]
 q=run(c);assert q.returncode==0,q.stderr
 original=d/'original-final.vcf';q=run(J+['GenotypeGVCFs','-R',str(ref),'-V',str(merged),'-O',str(original),'--create-output-variant-index','false']);assert q.returncode==0,q.stderr
 out=d/'rust-final.vcf';q=run(native(ref,merged,out));assert q.returncode==0,q.stderr;assert rows(out)==rows(original),(rows(out),rows(original));assert int(rows(out)[0].split('\t')[1])==500+offset
 before=out.read_bytes();assert run(native(ref,merged,out)).returncode!=0 and out.read_bytes()==before
 assert run(native(ref,merged,d/'default.vcf',False)).returncode!=0 and not (d/'default.vcf').exists()
 checks.append({'offset':offset,'contig_length':length,'absolute_SNP':500+offset,'exact_final_rows':rows(out),'unchanged_default_rejects':True,'original_merged_sha256':hashlib.sha256(merged.read_bytes()).hexdigest()})
base=O/'o4000'
for name in ['ref_mismatch','fai_offset','fai_length','dict_name','dict_m5','missing_fai','late_bad_row','extra_variant']:
 d=O/name;d.mkdir();ref=d/'ref.fa';merged=d/'input.g.vcf'
 for suffix in ['.fa','.fa.fai','.dict']:shutil.copyfile(base/('ref'+suffix),d/('ref'+suffix))
 shutil.copyfile(base/'original-merged.g.vcf',merged)
 if name=='ref_mismatch':
  s=merged.read_text();lines=s.splitlines();i=next(i for i,l in enumerate(lines) if not l.startswith('#') and ',<NON_REF>' in l);f=lines[i].split('\t');f[3]='C' if f[3]!='C' else 'G';lines[i]='\t'.join(f);merged.write_text('\n'.join(lines)+'\n')
 elif name.startswith('fai_'):
  path=d/'ref.fa.fai';f=path.read_text().strip().split('\t');i=2 if name=='fai_offset' else 1;f[i]=str(int(f[i])+1);path.write_text('\t'.join(f)+'\n')
 elif name=='dict_name':p=d/'ref.dict';p.write_text(p.read_text().replace('SN:chr1','SN:wrong'))
 elif name=='dict_m5':p=d/'ref.dict';s=p.read_text();p.write_text(s[:s.index('M5:')]+'M5:'+'0'*32+'\n')
 elif name=='missing_fai':(d/'ref.fa.fai').unlink()
 elif name=='late_bad_row':merged.write_text(merged.read_text()+'broken\n')
 else:merged.write_text(merged.read_text()+next(l for l in rows(merged) if ',<NON_REF>' in l)+'\n')
 before=set(d.iterdir());q=run(native(ref,merged,d/'new.vcf'));assert q.returncode!=0 and set(d.iterdir())==before,(name,q.stderr);guards.append({'name':name,'error':q.stderr.strip()})
result={'oracle':'GATK 4.7.0.0 independently merges and genotypes coordinate-translated synthetic diagnostics; no claim of untouched caller output','jar_sha256':lock['jar_sha256'],'checks':checks,'guards':guards,'new_BAM_or_caller':False,'reference_policy':'full streaming layout/dictionary/optional M5 validation, then per-record absolute FAI fetch','scope':'one contig <=16384 bases, reference file <=1 MiB; not only local disk reads'}
(O/'results.json').write_text(json.dumps(result,indent=2)+'\n');print('PASS',len(checks),'original full-row comparisons;',len(guards),'guards')
