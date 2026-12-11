"""Independent complete insertion Caller acceptance, restricted synthetic inputs."""
import argparse, concurrent.futures, hashlib, json, os, subprocess
from pathlib import Path
import pysam
p=argparse.ArgumentParser(description=__doc__)
for n in ('fixture','baseline','binary','output'):p.add_argument('--'+n,type=Path,required=True)
a=p.parse_args();o=a.output.resolve();o.mkdir(exist_ok=False);b=a.baseline.resolve();ref=a.fixture.resolve()/'ref.fa'
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
locked=json.loads((b/'results.json').read_text())
for n,h in locked['hashes'].items():assert sha(b/n)==h
with ref.open('rb') as f:assert hashlib.file_digest(f,'sha256').hexdigest()=='f3515e4ddd1dcd2856b20d8e2548ed319cb4eeab856cdc6a46a80992da02ad95'
commands=[]
def run(name,bam,target):
 c=[str(a.binary.resolve()),str(ref),str(bam),locked['geometry']['interval'],str(target)];commands.append(c)
 q=subprocess.run(c,capture_output=True,text=True,env=os.environ|{'PATH':''});(o/(name+'.log')).write_text(q.stdout+q.stderr);return q
out=o/'SIXINS.rust.g.vcf';q=run('positive',b/'SIXINS.bam',out);assert q.returncode==0,q.stderr
assert 'full reference audits: 1' in q.stderr
rows=lambda p:[x for x in p.read_text().splitlines() if not x.startswith('#')]
actual=rows(out);expected=rows(b/'SIXINS.broad.g.vcf');assert actual==expected
with pysam.VariantFile(str(out)) as v:parsed=list(v)
assert len(parsed)==29
variant=[r for r in parsed if r.alts!=('<NON_REF>',)];assert len(variant)==1
v=variant[0];assert v.stop==v.pos and len(v.ref)==1 and len(v.alts[0])==2
assert len(v.samples['SIXINS']['PL'])==28
blocks=[r for r in parsed if r.alts==('<NON_REF>',)]
assert all(len(r.samples['SIXINS']['PL'])==7 for r in blocks)
assert any(r.stop==v.pos-1 for r in blocks) and any(r.pos==v.pos+1 for r in blocks)
assert parsed[0].pos==int(locked['geometry']['interval'].split(':')[1].split('-')[0])
assert all(x.stop+1==y.pos for x,y in zip(parsed,parsed[1:]))
original=sha(out);q=run('existing',b/'SIXINS.bam',out);assert q.returncode!=0 and sha(out)==original
bad=o/'broken.bam';bad.write_bytes((b/'SIXINS.bam').read_bytes()[:-40]);Path(str(bad)+'.csi').write_bytes((b/'SIXINS.bam.csi').read_bytes())
wrong=o/'wrong-index.bam';wrong.write_bytes((b/'SIXINS.bam').read_bytes());Path(str(wrong)+'.csi').write_bytes(b'invalid')
complex_bam=o/'unsupported-3I.bam'
with pysam.AlignmentFile(str(b/'SIXINS.bam'),'rb') as src, pysam.AlignmentFile(str(complex_bam),'wb',header=src.header) as dst:
 for r in src:
  if len(r.cigartuples)==3:
   left,_,right=r.cigartuples;at=left[1];seq=r.query_sequence;qs=list(r.query_qualities)
   r.cigartuples=[left,(1,3),right];r.query_sequence=seq[:at]+seq[at]*2+seq[at:];r.query_qualities=qs[:at]+[qs[at]]*2+qs[at:]
  dst.write(r)
pysam.index('-c',str(complex_bam))
jobs=[('truncated',bad),('bad-index',wrong),('unsupported-3I',complex_bam),('no-insertion',b/'INSREF.bam')]
def negative(job):
 name,bam=job;target=o/(name+'.g.vcf');r=run(name,bam,target);assert r.returncode!=0 and not target.exists();return name,r.stderr.strip()
with concurrent.futures.ThreadPoolExecutor(max_workers=2) as pool:neg=dict(pool.map(negative,jobs))
assert not list(o.glob('.gatk*'))
report={'exact_data_rows':len(actual),'reference_blocks':len(blocks),'HTSlib_rendered_variant':str(v).strip(),'all_28_variant_PL_and_7_block_PL':True,'contiguous_END_and_anchor_only_span':True,'HTSlib':pysam.__samtools_version__,'one_reference_audit':True,'empty_PATH':True,'no_clobber':True,'negative':neg,'sha256':sha(out),'public_CLI_changed':False,'Combine_Genotype_tested':False}
(o/'results.json').write_text(json.dumps(report,indent=2)+'\n');(o/'commands.json').write_text(json.dumps(commands,indent=2)+'\n');print(json.dumps(report))
