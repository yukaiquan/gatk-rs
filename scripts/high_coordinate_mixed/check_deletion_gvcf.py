"""Same locked synthetic deletion: full Rust gVCF and atomic failure checks."""
import argparse,hashlib,json,os,subprocess
from pathlib import Path
import pysam
p=argparse.ArgumentParser(description=__doc__)
for k in ('fixture','baseline','bin-dir','output'):p.add_argument('--'+k,type=Path,required=True)
a=p.parse_args();b=a.baseline.resolve();o=a.output.resolve();bins=a.bin_dir.resolve()
for n,h in json.loads((b/'sha256.json').read_text()).items():assert hashlib.sha256((b/n).read_bytes()).hexdigest()==h,n
for n,h in json.loads(Path(__file__).with_name('hexaploid-caller-sha256.json').read_text())['inputs'].items():assert hashlib.sha256((a.fixture/n).read_bytes()).hexdigest()==h,n
o.mkdir(exist_ok=False);commands=[]
def run(label,bam):
 target=o/(label+'.g.vcf');cmd=[str(bins/'check_deletion_gvcf_dev'),str(a.fixture.resolve()/'ref.fa'),str(bam),'artificialHigh:900-1400',str(target)];commands.append(cmd)
 r=subprocess.run(cmd,env=os.environ|{'PATH':''},capture_output=True,text=True);(o/(label+'.log')).write_text(r.stdout+r.stderr);return r,target
r,target=run('deletion',b/'DEL.bam');assert r.returncode==0,r.stderr
# Broad is comparison-only; never passed to Rust.
rows=lambda p:[s for s in p.read_text().splitlines() if not s.startswith('#')]
assert rows(target)==rows(b/'broad.g.vcf') and len(rows(target))==22
with pysam.VariantFile(str(target)) as f:
 records=list(f);assert len(records)==22
 assert len([r for r in records if r.alts!=('<NON_REF>',)])==1
 assert not any(r.pos==1170 for r in records)
 assert records[10].stop==1168 and records[12].pos==1171
old=target.read_bytes();r,t=run('deletion',b/'DEL.bam');assert r.returncode!=0 and t.read_bytes()==old
bad=o/'truncated.bam';bad.write_bytes((b/'DEL.bam').read_bytes()[:-40]);r,t=run('truncated',bad);assert r.returncode!=0 and not t.exists()
complex_bam=o/'complex.bam'
with pysam.AlignmentFile(str(b/'DEL.bam'),'rb') as src,pysam.AlignmentFile(str(complex_bam),'wb',header=src.header) as dst:
 for i,r in enumerate(src):
  if i==0:
   cigar=r.cigartuples;assert cigar[0][0]==0 and cigar[0][1]>1
   r.cigartuples=[(4,1),(0,cigar[0][1]-1),*cigar[1:]]
  dst.write(r)
r,t=run('complex',complex_bam);assert r.returncode!=0 and not t.exists()
assert not any(p.name.startswith('.gatk') for p in o.iterdir())
(o/'commands.json').write_text(json.dumps(commands,indent=2)+'\n')
result={'full_data_rows_byte_exact':22,'reference_blocks':21,'variant_rows':1,'HTSlib':pysam.__samtools_version__,'empty_PATH':True,'source':'gatk-rust-single-deletion-development','negative':['existing target unchanged','late BAM truncation no output','softclip plus deletion rejected no output'],'default_CLI_changed':False,'not_verified':['general indels','polyploid deletion','downstream producer admission','BGZF/CSI output']}
assert '##source='+result['source']+'\n' in target.read_text()
(o/'results.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps(result))
