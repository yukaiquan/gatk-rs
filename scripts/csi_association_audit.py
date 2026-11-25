#!/usr/bin/env python3
"""Bounded CSI association: artificial text + approved positive-depth region file."""
import argparse,pathlib,subprocess,json,hashlib,gzip,shutil
import pysam
R=pathlib.Path(__file__).resolve().parents[1];p=argparse.ArgumentParser();p.add_argument('--out',required=True);O=pathlib.Path(p.parse_args().out).resolve();O.mkdir(parents=True,exist_ok=False)
header='##fileformat=VCFv4.2\n##contig=<ID=label,length=100000>\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n'
text=header+'label\t10\t.\tA\tT\t.\t.\t.\n'
frozen=R/'tests/work/region-chain-session-v2/SR.g.vcf';saved=frozen.read_text();oracle=json.loads((R/'docs/core-region-input-results.json').read_text());assert [l for l in saved.splitlines() if not l.startswith('#')]==next(c['merged_rows'] for c in oracle['cases'] if c['order']=='SR')
for l in saved.splitlines():
 if l.startswith('#'):continue
 f=l.split('\t');fmt=f[8].split(':')
 for x in f[9:]:
  d=dict(zip(fmt,x.split(':')))
  assert d.get('DP','.')=='.' or int(d['DP'])>0
(O/'main.rs').write_text('fn main()->Result<(),Box<dyn std::error::Error>>{let a:Vec<_>=std::env::args().skip(1).collect();let s=gatk_rust::csi_association::read_checked(std::fs::File::open(&a[0])?,std::fs::File::open(&a[1])?)?;print!("{s}");Ok(())}')
(O/'Cargo.toml').write_text('[package]\nname="csi-association-audit"\nversion="0.0.0"\nedition="2024"\n[workspace]\n[[bin]]\nname="driver"\npath="main.rs"\n[dependencies]\ngatk-rust={path='+json.dumps(str(R))+'}\n')
q=subprocess.run([str(R/'scripts/cargo-local'),'build','--offline','--manifest-path',str(O/'Cargo.toml')],capture_output=True,text=True);assert q.returncode==0,q.stderr
B=O/'target/debug/driver';checks=[]
def make(name,t):
 f=O/(name+'.vcf');f.write_text(t);gz=pathlib.Path(str(f)+'.gz');pysam.tabix_compress(str(f),str(gz));pysam.tabix_index(str(gz),preset='vcf',csi=True);return gz,pathlib.Path(str(gz)+'.csi')
def check(name,data,idx,want):
 q=subprocess.run([str(B),str(data),str(idx)],env={'PATH':''},capture_output=True,text=True)
 if want is not None:assert q.returncode==0 and q.stdout==want,(name,q.stderr)
 else:assert q.returncode!=0,name
 checks.append(dict(case=name,accepted=q.returncode==0,error=q.stderr.strip()))
for name,t in [('text',text),('region',saved),('empty',header),('longline',header.replace('#CHROM','##note='+'x'*70000+'\n#CHROM')+'label\t10\t.\tA\tT\t.\t.\t.\n')]:
 gz,idx=make(name,t);check(name+'-htslib',gz,idx,t)
 native=O/(name+'.native.csi');q=subprocess.run([str(R/'target/debug/gatkrs'),'IndexFeatureFile','-I',str(gz),'-O',str(native),'--rust-index-format','CSI'],capture_output=True,text=True);assert q.returncode==0,q.stderr;check(name+'-native',gz,native,t)
 for side in [idx,native]:
  with pysam.TabixFile(str(gz),index=str(side)) as tb:
   if name!='empty':assert list(tb.fetch('chr1' if name=='region' else 'label',0,100000))==[l for l in t.splitlines() if not l.startswith('#')]
base=O/'text.vcf.gz'
for name,t in [('contig',text.replace('label','other')),('position',text.replace('\t10\t','\t40000\t')),('offset',text.replace('#CHROM','##note=padding\n#CHROM'))]:
 gz,idx=make(name,t);check('wrong-'+name,base,idx,None)
# Reuse a real empty index with a nonempty file; structural validation alone passes.
check('empty-sidecar',base,O/'empty.vcf.gz.csi',None)
# A content-only substitution with identical record geometry is deliberately not detectable.
other,_=make('same-layout',text.replace('\tA\tT\t','\tC\tG\t'));check('same-layout-not-identity',other,O/'text.vcf.gz.csi',text.replace('\tA\tT\t','\tC\tG\t'))
report=dict(checks=checks,htslib=pysam.__version__,frozen_sha256=hashlib.sha256(frozen.read_bytes()).hexdigest(),scope='finite association checks; same-layout replacement remains undetectable; no genotype/caller executed')
(O/'results.json').write_text(json.dumps(report,indent=2)+'\n');print('PASS',len(checks),'association cases')
