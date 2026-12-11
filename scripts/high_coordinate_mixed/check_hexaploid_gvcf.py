"""Complete developer gVCF cold comparison; oracle is never a Rust input."""
import argparse,hashlib,json,os,subprocess
from pathlib import Path
import pysam
p=argparse.ArgumentParser(description=__doc__)
for k in ('fixture','oracle','checker','output'):p.add_argument('--'+k,type=Path,required=True)
a=p.parse_args();w=a.fixture.resolve();o=a.output.resolve();m=json.loads(Path(__file__).with_name('hexaploid-caller-sha256.json').read_text())
for n,h in m['inputs'].items():assert hashlib.sha256((w/n).read_bytes()).hexdigest()==h,n
assert hashlib.sha256(a.oracle.read_bytes()).hexdigest()==m['oracle_sha256'];o.mkdir(exist_ok=False)
def run(bam,interval,target):return subprocess.run([str(a.checker.resolve()),str(w/'ref.fa'),str(bam),interval,str(target),"6"],env=os.environ|{'PATH':''},capture_output=True,text=True)
t=o/'six.g.vcf';q=run(w/'A.bam','artificialHigh:900-1400',t);assert q.returncode==0 and q.stdout=='',q.stderr
rows=lambda p:[l for l in p.read_text().splitlines() if not l.startswith('#')]
assert rows(t)==rows(a.oracle) and len(rows(t))==22
assert '##source=gatk-rust-hexaploid-snp-development\n' in t.read_text()
with pysam.VariantFile(str(t)) as f:
 records=list(f);assert len(records)==22
 for r in records:assert len(r.samples['A']['GT'])==6
 for r in records:assert len(r.samples['A']['PL'])==(7 if r.alts==('<NON_REF>',) else 28)
 assert sum(r.alts==('<NON_REF>',) for r in records)==21
with pysam.VariantFile(str(t)) as f,pysam.VariantFile(str(o/'htslib.g.vcf'),'w',header=f.header) as writer:
 for r in f:writer.write(r)
before=t.read_bytes();q=run(w/'A.bam','artificialHigh:900-1400',t);assert q.returncode!=0 and t.read_bytes()==before
bad=o/'truncated.bam';data=(w/'A.bam').read_bytes();bad.write_bytes(data[:len(data)//2])
for name,bam,interval in [('truncated',bad,'artificialHigh:900-1400'),('geometry',w/'A.bam','artificialHigh:1145-1190')]:
 target=o/(name+'.must-not-exist');q=run(bam,interval,target);assert q.returncode!=0 and q.stdout=='' and not target.exists();(o/(name+'.log')).write_text(q.stderr)
q=run(w/'A.bam','artificialHigh:900-1400',o/'absent'/'file.g.vcf');assert q.returncode!=0 and not (o/'absent').exists()
q=subprocess.run([str(a.checker.resolve()),str(w/'ref.fa'),str(w/'A.bam'),'artificialHigh:900-1400',str(o/'wrong-ploidy'),'8'],capture_output=True,text=True);assert q.returncode!=0 and not (o/'wrong-ploidy').exists()
r={'ploidy':6,'SNP_PL_width':28,'reference_PL_width':7,'complete_developer_gvcf':True,'data_rows_byte_exact':22,'variant_rows':1,'reference_blocks':21,'HTSlib':pysam.__samtools_version__,'runtime_PATH':'empty','negative':['existing target','truncated BAM','unsupported geometry','missing parent'],'default_CLI_changed':False,'production_supported':False}
(o/'results.json').write_text(json.dumps(r,indent=2)+'\n');print(json.dumps(r))
