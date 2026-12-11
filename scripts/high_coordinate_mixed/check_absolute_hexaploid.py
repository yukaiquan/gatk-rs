"""Locked artificial high-coordinate six-ploid Caller; Broad is an independent oracle only."""
import argparse, hashlib, json, os, subprocess
from pathlib import Path
import pysam
p=argparse.ArgumentParser(description=__doc__)
for k in ('fixture','jar','bin-dir','output'): p.add_argument('--'+k,type=Path,required=True)
a=p.parse_args();w=a.fixture.resolve();o=a.output.resolve();bins=a.bin_dir.resolve()
def sha(p):
 with p.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
for n,h in json.loads((w/'input-sha256.json').read_text()).items(): assert sha(w/n)==h,n
assert sha(a.jar)=='882e180707e0e6887885853fc486fa54098620fe9a80bdcdaaa655c7e3861365'
o.mkdir(exist_ok=False);commands=[]
def run(cmd,label,empty=False):
 commands.append(cmd);r=subprocess.run(cmd,capture_output=True,text=True,env=os.environ|({'PATH':''} if empty else {}));(o/(label+'.log')).write_text(r.stdout+r.stderr);(o/'commands.json').write_text(json.dumps(commands,indent=2)+'\n');return r
interval='artificialHigh:536871812-536872312'
q=run(['java','-Xmx512m','-jar',str(a.jar.resolve()),'HaplotypeCaller','-R',str(w/'ref.fa'),'-I',str(w/'A.bam'),'-L',interval,'-ERC','GVCF','--sample-ploidy','6','-O',str(o/'broad.g.vcf'),'-OVI','false'],'Broad')
assert q.returncode==0,q.stderr
checker=bins/'check_absolute_hexaploid_dev'
def call(bam,region,target,label,ref=None):return run([str(checker),str(ref or w/'ref.fa'),str(bam),region,str(target)],label,True)
t=o/'rust.g.vcf';q=call(w/'A.bam',interval,t,'Rust');assert q.returncode==0,q.stderr
assert q.stderr.strip()=='full reference audits: 1' and not q.stdout
rows=lambda p:[l for l in p.read_text().splitlines() if not l.startswith('#')]
x,y=rows(t),rows(o/'broad.g.vcf')
if x!=y:
 (o/'first-difference.json').write_text(json.dumps(next(((i,r,b) for i,(r,b) in enumerate(zip(x,y)) if r!=b),('length',len(x),len(y))),indent=2));raise AssertionError('data row mismatch')
assert len(x)==22
with pysam.VariantFile(str(t)) as f:
 records=list(f);assert all(len(r.samples['A']['GT'])==6 for r in records)
 assert all(len(r.samples['A']['PL'])==(7 if r.alts==('<NON_REF>',) else 28) for r in records)
 assert [r.pos for r in records if r.alts!=('<NON_REF>',)]==[536872081]
gz=o/'rust.g.vcf.gz';pysam.tabix_compress(str(t),str(gz),force=False);pysam.tabix_index(str(gz),preset='vcf',csi=True)
queries=[]
with pysam.VariantFile(str(gz)) as f:
 for lo,hi in [(536871811,536871811),(536871812,536871812),(536872080,536872080),(536872081,536872081),(536872082,536872082),(536872312,536872312),(536872313,536872313)]:
  got=[str(r).strip() for r in f.fetch('artificialHigh',lo-1,hi)];expected=[str(r).strip() for r in records if r.start<hi and r.stop>=lo];assert got==expected;queries.append([lo,hi,len(got)])
before=t.read_bytes();q=call(w/'A.bam',interval,t,'existing');assert q.returncode!=0 and t.read_bytes()==before
bad=o/'bad.bam';bad.write_bytes((w/'A.bam').read_bytes()[:64]);Path(str(bad)+'.csi').write_bytes((w/'A.bam.csi').read_bytes())
missing=o/'missing.bam';missing.write_bytes((w/'A.bam').read_bytes())
for name,bam,region,ref in [('truncated',bad,interval,None),('missing-CSI',missing,interval,None),('outside-window',w/'A.bam','artificialHigh:536872060-536872100',None),('wrong-reference',w/'A.bam',interval,w.parent.parent/'same-alt-low'/'ref.fa')]:
 target=o/(name+'.must-not-exist');q=call(bam,region,target,name,ref);assert q.returncode!=0 and not target.exists() and not q.stdout
q=run([str(bins/'check_absolute_snp_dev'),str(w/'ref.fa'),str(w/'A.bam'),interval,str(o/'diploid.g.vcf')],'diploid',True);assert q.returncode==0 and rows(o/'diploid.g.vcf')==rows(w/'broad.g.vcf'),q.stderr
result={'data_rows_byte_exact':22,'variant_rows':1,'reference_blocks':21,'ploidy':6,'SNP_PL_width':28,'reference_PL_width':7,'full_reference_audits':1,'runtime_PATH':'empty','diploid_rows_byte_exact':22,'HTSlib':pysam.__samtools_version__,'CSI_created_by':'HTSlib, not Rust producer','queries':queries,'negatives':['existing target','truncated BAM','missing CSI','outside window','wrong reference'],'public_CLI_changed':False,'downstream_hexaploid_supported':False}
(o/'results.json').write_text(json.dumps(result,indent=2)+'\n');(o/'sha256.json').write_text(json.dumps({n:sha(o/n) for n in ['broad.g.vcf','rust.g.vcf','rust.g.vcf.gz','rust.g.vcf.gz.csi']},indent=2)+'\n');print(json.dumps(result))
