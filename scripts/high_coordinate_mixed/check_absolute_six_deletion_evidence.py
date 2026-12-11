"""Same locked artificial deletion: assembly/PairHMM numeric comparison only."""
import argparse, ast, hashlib, json, os, subprocess
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import pysam
p = argparse.ArgumentParser(description=__doc__)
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
region='artificialHigh:536871812-536872312'
commands={}
def run(label,bam,interval=region,ref=None,exe='check_absolute_six_deletion_evidence_dev',extra=()):
    c=[str(bins/exe),str(ref or w/'ref.fa'),str(bam),interval,*extra]
    r=subprocess.run(c,capture_output=True,text=True,env=os.environ|{'PATH':''})
    (o/(label+'.stdout')).write_text(r.stdout);(o/(label+'.stderr')).write_text(r.stderr)
    return c,r
c,r=run('numeric',b/'SIXDEL.bam');commands['numeric']=c
assert r.returncode==0,r.stderr
assert r.stderr.strip()=='full reference audits: 1'
x=r.stdout.splitlines()[1].split('\t')
with pysam.VariantFile(str(b/'broad.g.vcf')) as f:
    v=next(v for v in f if v.alts!=('<NON_REF>',));sample=v.samples['SIXDEL']
assert (int(x[0]),x[1],x[2])==(v.pos,v.ref,v.alts[0])
assert tuple(ast.literal_eval(x[3]))==sample['GT']
assert int(x[4])==sample['GQ']
assert tuple(ast.literal_eval(x[5]))==sample['AD']
assert tuple(ast.literal_eval(x[6]))==sample['PL']
assert int(x[7])==sample['DP']
# A valid BAM with unsupported clip+deletion; no output should be returned.
bad=o/'complex.bam'
with pysam.AlignmentFile(str(b/'SIXDEL.bam'),'rb') as src,pysam.AlignmentFile(str(bad),'wb',header=src.header) as dst:
    for i,read in enumerate(src):
        if i==0:
            cigar=read.cigartuples;assert cigar[0][0]==0 and cigar[0][1]>1
            read.cigartuples=[(4,1),(0,cigar[0][1]-1),*cigar[1:]]
        dst.write(read)
pysam.index('-c',str(bad))
missing=o/'missing.bam';missing.write_bytes((b/'SIXDEL.bam').read_bytes())
jobs=[('complex',bad,region,None),('boundary',b/'SIXDEL.bam','artificialHigh:536872070-536872100',None),('missing-CSI',missing,region,None),('wrong-reference',b/'SIXDEL.bam',region,w.parent.parent/'same-alt-low'/'ref.fa')]
neg={}
with ThreadPoolExecutor(max_workers=2) as pool:
    for job,(c,r) in zip(jobs,pool.map(lambda j:run(*j),jobs)):
        commands[job[0]]=c
        assert r.returncode!=0 and not r.stdout,(job,r.stderr)
        neg[job[0]]=r.stderr.strip()
(o/'commands.json').write_text(json.dumps(commands,indent=2)+'\n')
result={'matched':['POS','REF','ALT','six-ploid GT','GQ','AD','all 28 NON_REF PL'],
 'evidence_count_equals_fixture_DP':int(x[7]),'numeric_output':x,'full_reference_audits':1,
 'negatives':neg,'gVCF_emitted':False,'not_verified':['QUAL','INFO','28 reference blocks','gVCF BGZF/CSI','downstream'],
 'public_CLI_changed':False,'reference_and_oracle_hashes_checked':True}
(o/'results.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps(result))
