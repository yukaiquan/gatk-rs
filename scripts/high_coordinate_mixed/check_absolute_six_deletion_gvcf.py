"""Locked artificial absolute six-ploid deletion: independent complete gVCF acceptance."""
import argparse, hashlib, json, os, subprocess
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import pysam
p=argparse.ArgumentParser(description=__doc__)
for n in ('fixture','baseline','bin-dir','output'):
    p.add_argument('--'+n,type=Path,required=True)
a=p.parse_args();w=a.fixture.resolve();b=a.baseline.resolve();o=a.output.resolve();bins=a.bin_dir.resolve()
def sha(p):
    with p.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
locked=json.loads((b/'results.json').read_text())
assert sha(w/'ref.fa')==locked['reference_sha256']
for n,h in locked['artifacts_sha256'].items():assert sha(b/n)==h,n
for n,h in json.loads((w/'input-sha256.json').read_text()).items():assert sha(w/n)==h,n
o.mkdir(exist_ok=False)
region='artificialHigh:536871812-536872312';commands={}
def run(label,bam,interval=region,ref=None,target=None):
    t=target or o/(label+'.g.vcf')
    c=[str(bins/'check_absolute_six_deletion_gvcf_dev'),str(ref or w/'ref.fa'),str(bam),interval,str(t)]
    r=subprocess.run(c,capture_output=True,text=True,env=os.environ|{'PATH':''})
    (o/(label+'.log')).write_text(r.stdout+r.stderr)
    return c,r,t
c,r,t=run('rust',b/'SIXDEL.bam');commands['rust']=c
assert r.returncode==0 and not r.stdout,r.stderr
assert r.stderr.strip()=='full reference audits: 1'
rows=lambda p:[s for s in p.read_text().splitlines() if not s.startswith('#')]
x,y=rows(t),rows(b/'broad.g.vcf')
diffs=[{'index':i,'Rust':a,'Broad':b} for i,(a,b) in enumerate(zip(x,y)) if a!=b]
(o/'row-differences.json').write_text(json.dumps(diffs,indent=2)+'\n')
assert len(x)==len(y)==29 and not diffs
assert '##source=gatk-rust-absolute-six-deletion-development-v1\n' in t.read_text()
with pysam.VariantFile(str(t)) as f:
    records=list(f)
assert len(records)==29
v=next(v for v in records if v.alts!=('<NON_REF>',));anchor=v.pos
assert len(v.samples['SIXDEL']['GT'])==6 and len(v.samples['SIXDEL']['PL'])==28
refblocks=[r for r in records if r.alts==('<NON_REF>',)]
assert len(refblocks)==28 and all(len(r.samples['SIXDEL']['PL'])==7 for r in refblocks)
assert all(r.stop<anchor or r.pos>anchor+1 for r in refblocks)
assert any(r.stop==anchor-1 for r in refblocks) and any(r.pos==anchor+2 for r in refblocks)
assert any(r.samples['SIXDEL']['DP']==0 for r in refblocks)
before=sha(t);c,r,_=run('exists',b/'SIXDEL.bam',target=t);commands['exists']=c
assert r.returncode!=0 and before==sha(t)
complex_bam=o/'complex.bam'
with pysam.AlignmentFile(str(b/'SIXDEL.bam'),'rb') as src,pysam.AlignmentFile(str(complex_bam),'wb',header=src.header) as dst:
    for i,read in enumerate(src):
        if i==0:
            cigar=read.cigartuples
            read.cigartuples=[(4,1),(0,cigar[0][1]-1),*cigar[1:]]
        dst.write(read)
pysam.index('-c',str(complex_bam))
truncated=o/'truncated.bam';truncated.write_bytes((b/'SIXDEL.bam').read_bytes()[:-40]);Path(str(truncated)+'.csi').write_bytes((b/'SIXDEL.bam.csi').read_bytes())
missing=o/'missing.bam';missing.write_bytes((b/'SIXDEL.bam').read_bytes())
jobs=[('complex',complex_bam,region,None),('truncated',truncated,region,None),('boundary',b/'SIXDEL.bam','artificialHigh:536872070-536872100',None),('missing-CSI',missing,region,None),('wrong-reference',b/'SIXDEL.bam',region,w.parent.parent/'same-alt-low'/'ref.fa')]
neg={}
with ThreadPoolExecutor(max_workers=2) as pool:
    for job,(c,r,t) in zip(jobs,pool.map(lambda j:run(*j),jobs)):
        commands[job[0]]=c
        assert r.returncode!=0 and not r.stdout and not t.exists(),(job,r.stderr)
        neg[job[0]]=r.stderr.strip()
(o/'commands.json').write_text(json.dumps(commands,indent=2)+'\n')
result={'data_rows_byte_exact':29,'reference_blocks':28,'variant_rows':1,'variant_POS':anchor,
 'deletion_REF':v.ref,'deletion_ALT':v.alts,'full_reference_audits':1,'HTSlib':pysam.__samtools_version__,
 'transport':'plain gVCF only','source':'truthful isolated Rust producer; no downstream admission',
 'negatives':neg,'existing_output_unchanged':True,'public_CLI_changed':False,
 'runtime_PATH':'empty','Broad_is_runtime_input':False,'Rust_sha256':sha(o/'rust.g.vcf')}
(o/'results.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps(result))
