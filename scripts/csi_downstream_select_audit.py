#!/usr/bin/env python3
"""Installed actual CSI final -> SelectVariants; original plain equivalent oracle."""
import argparse,gzip,hashlib,json,pathlib,subprocess
import pysam
R=pathlib.Path(__file__).resolve().parents[1];p=argparse.ArgumentParser();p.add_argument('--bin',required=True,type=pathlib.Path);p.add_argument('--out',required=True,type=pathlib.Path);a=p.parse_args();B=a.bin.resolve();O=a.out.resolve();O.mkdir(parents=True,exist_ok=False)
D=R/'tests/work/region-bundle-installed-final';F=R/'tests/work/nonref-likelihoods/balanced24/ref.fa';J=R/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar';sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest();assert sha(J)=='882e180707e0e6887885853fc486fa54098620fe9a80bdcdaaa655c7e3861365'
manifest=json.loads((D/'results.json').read_text());hashes={str(F):sha(F)};checks=[];guards=[]
def run(c,rust=False):return subprocess.run(list(map(str,c)),cwd='/tmp',env={'PATH':''} if rust else None,capture_output=True,text=True,timeout=90)
def cmd(src,out,kind,ref=F,rust=True):return ([B,'SelectVariants','--rust-stream-output','true'] if rust else ['java','-XX:-UsePerfData','-Xmx512m','-jar',J,'SelectVariants'])+['-V',src,'-O',out,'-select-type',kind,'-OVI','false','--add-output-vcf-command-line','false']+(['-R',ref] if ref else [])
def text(p):return gzip.decompress(p.read_bytes()).decode() if str(p).endswith('.gz') else p.read_text()
def rows(t):return [l for l in t.splitlines() if not l.startswith('#')]
def nostage():assert not list(O.rglob('.gatk-*'))
for order in ['SR','RS']:
 src=D/(order+'-final')/'final.vcf.gz';idx=pathlib.Path(str(src)+'.csi');hashes[str(src)]=sha(src);hashes[str(idx)]=sha(idx)
 assert rows(text(src))==next(c['final_rows'] for c in manifest['checks'] if c['order']==order)
 plain=O/(order+'.input.vcf');plain.write_text(text(src))
 for kind in ['SNP','INDEL']:
  original=O/f'{order}-{kind}.original.vcf';q=run(cmd(plain,original,kind,rust=False));assert q.returncode==0,q.stderr
  for suffix in ['.vcf','.vcf.gz']:
   out=O/(order+'-'+kind+suffix);q=run(cmd(src,out,kind),True);assert q.returncode==0,q.stderr
   actual=text(out);assert actual==original.read_text(),(order,kind,actual,original.read_text())
   with pysam.VariantFile(str(out)) as v:
    count=sum(1 for _ in v);assert count==(1 if kind=='SNP' else 0);assert list(v.header.samples)==['REF','sample']
   before=sha(out);q=run(cmd(src,out,kind),True);assert q.returncode!=0 and sha(out)==before;guards.append('existing-'+out.name)
   checks.append(dict(order=order,kind=kind,output=suffix,complete_text=actual))
  out=O/(order+'-'+kind+'.plain-mode.vcf');c=cmd(plain,out,kind);i=c.index('--rust-stream-output');del c[i:i+2];q=run(c,True);assert q.returncode==0 and out.read_text()==original.read_text();checks.append(dict(order=order,kind=kind,mode='bounded-plain',complete_text=out.read_text()))
 # Default metadata behavior is deliberately unchanged, with differences recorded.
 no_ref=O/(order+'.no-reference.vcf');q=run(cmd(src,no_ref,'SNP',None),True);assert q.returncode==0,q.stderr
 original=O/(order+'.original-no-reference.vcf');q=run(cmd(plain,original,'SNP',None,False));assert q.returncode==0,q.stderr
 assert rows(no_ref.read_text())==rows(original.read_text())
 checks.append(dict(order=order,mode='default-no-reference',records=rows(no_ref.read_text()),rust_header=[l for l in no_ref.read_text().splitlines() if l.startswith('#')],original_header=[l for l in original.read_text().splitlines() if l.startswith('#')]))
# Pinned original CSI support is measured separately, not silently treated as equivalent.
src=D/'SR-final/final.vcf.gz';q=run(cmd(src,O/'original-csi.vcf','SNP',rust=False));csi_original=dict(returncode=q.returncode,stderr=q.stderr[-2400:]);assert q.returncode!=0
base=text(src)
for label,data in [('dictionary-length',base.replace('length=1600','length=1601')),('late-malformed',base+'broken\n'),('unknown-contig',base.replace('ID=chr1','ID=other').replace('chr1\t','other\t'))]:
 inp=O/(label+'.vcf');inp.write_text(data);out=O/(label+'.out.vcf');q=run(cmd(inp,out,'INDEL'),True);assert q.returncode!=0 and not out.exists();guards.append(dict(case=label,error=q.stderr.strip()))
 if label in ['dictionary-length','unknown-contig']:
  q=run(cmd(inp,O/(label+'.original.vcf'),'INDEL',rust=False));assert q.returncode!=0;guards.append(dict(case=label+'-original-rejection',error=q.stderr[-1200:]))
for label,ref in [('missing-ref',O/'missing.fa'),('missing-fai',O/'copy.fa')]:
 if label=='missing-fai':ref.write_bytes(F.read_bytes())
 out=O/(label+'.out.vcf');q=run(cmd(src,out,'INDEL',ref),True);assert q.returncode!=0 and not out.exists();guards.append(label)
# Wrong allele REF is not a reference-allele validation request in SelectVariants.
wrong=O/'wrong-allele.vcf';wrong.write_text(base.replace('chr1\t500\t.\tT\tA','chr1\t500\t.\tG\tA'))
ro=O/'wrong-allele.rust.vcf';jo=O/'wrong-allele.original.vcf'
for rust,out in [(True,ro),(False,jo)]:
 q=run(cmd(wrong,out,'SNP',rust=rust),rust);assert q.returncode==0,q.stderr
assert ro.read_text()==jo.read_text();guards.append('reference-allele-not-validated')
nostage();assert hashes=={p:sha(pathlib.Path(p)) for p in hashes}
(O/'results.json').write_text(json.dumps(dict(checks=checks,guards=guards,input_hashes=hashes,binary_sha256=sha(B),original_csi=csi_original),indent=2)+'\n');print('PASS',len(checks),'comparisons',len(guards),'guards')
