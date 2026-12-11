"""Audited 2I Caller acceptance only; stop before publishing on any row mismatch."""
import argparse,concurrent.futures,hashlib,json,os,subprocess,time
from pathlib import Path
import pysam
p=argparse.ArgumentParser(description=__doc__)
for n in ('fixture','baseline','bin-dir','output'):p.add_argument('--'+n,type=Path,required=True)
a=p.parse_args();o=a.output.resolve();o.mkdir(exist_ok=False);base=a.baseline.resolve();ref=a.fixture.resolve()/'ref.fa';bins=a.bin_dir.resolve();r=json.loads((base/'results.json').read_text());commands={};times={}
def sha(p):
 with p.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
assert sha(ref)==r['reference_sha256']
for n,h in r['hashes'].items():assert sha(base/n)==h
region=r['region'];bam=base/'INSERT2.bam'
def run(label,exe,args):
 c=[str(bins/exe)]+list(map(str,args));commands[label]=c;t=time.monotonic();q=subprocess.run(c,capture_output=True,text=True,env=os.environ|{'PATH':''});times[label]=time.monotonic()-t;(o/(label+'.stdout')).write_text(q.stdout);(o/(label+'.log')).write_text(q.stderr);(o/'commands.json').write_text(json.dumps(commands,indent=2)+'\n');return q
q=run('rows','check_absolute_six_insertion_rows_dev',[ref,bam,region]);assert q.returncode==0,q.stderr
actual=q.stdout.splitlines();expected=r['Broad_rows'];equal=actual==expected
report={'all_data_rows_equal':equal,'row_count':len(actual),'times':times,'public_CLI_changed':False,'downstream_tested':False}
if not equal:
 first=next((i for i,(x,y) in enumerate(zip(actual,expected)) if x!=y),min(len(actual),len(expected)));report['first_difference']={'row':first,'Rust':actual[first:first+1],'Broad':expected[first:first+1]};(o/'results.json').write_text(json.dumps(report,indent=2)+'\n');raise RuntimeError('rows differ; no complete gVCF requested')
exe='check_absolute_six_insertion_gvcf_dev';target=o/'INSERT2.rust.g.vcf';q=run('publish',exe,[ref,bam,region,target]);assert q.returncode==0,q.stderr
assert [x for x in target.read_text().splitlines() if not x.startswith('#')]==expected
with pysam.VariantFile(str(target)) as f:records=list(f)
v=[x for x in records if x.alts!=('<NON_REF>',)];assert len(v)==1 and len(v[0].alts[0])==3 and v[0].stop==v[0].pos
assert len(v[0].samples['INSERT2']['PL'])==28
assert all(len(x.samples['INSERT2']['PL'])==7 for x in records if x.alts==('<NON_REF>',))
assert all(x.stop+1==y.pos for x,y in zip(records,records[1:]))
before=sha(target);q=run('existing',exe,[ref,bam,region,target]);assert q.returncode!=0 and sha(target)==before
bad=o/'broken.bam';bad.write_bytes(bam.read_bytes()[:-40]);Path(str(bad)+'.csi').write_bytes(Path(str(bam)+'.csi').read_bytes())
wrong=o/'wrong-index.bam';wrong.write_bytes(bam.read_bytes());Path(str(wrong)+'.csi').write_bytes(b'invalid')
wide=o/'unsupported-3I.bam'
with pysam.AlignmentFile(str(bam),'rb') as src,pysam.AlignmentFile(str(wide),'wb',header=src.header) as dst:
 for rec in src:
  if len(rec.cigartuples)==3:
   left,_,right=rec.cigartuples;at=left[1];seq=rec.query_sequence;qs=list(rec.query_qualities);rec.cigartuples=[left,(1,3),right];rec.query_sequence=seq[:at]+seq[at]+seq[at:];rec.query_qualities=qs[:at]+[qs[at]]+qs[at:]
  dst.write(rec)
pysam.index('-c',str(wide))
def negative(job):
 name,path=job;t=o/(name+'.g.vcf');q=run(name,exe,[ref,path,region,t]);assert q.returncode!=0 and not t.exists();return name,q.stderr.strip()
with concurrent.futures.ThreadPoolExecutor(max_workers=2) as pool:neg=dict(pool.map(negative,[('truncated',bad),('bad-index',wrong),('unsupported-3I',wide)]))
report.update({'negative':neg,'no_clobber':True,'HTSlib':pysam.__samtools_version__,'variant':str(v[0]).strip(),'all_28_PL_and_7_block_PL':True,'contiguous_reference_blocks':True,'reference_audits_each':1,'sha256':before,'times':times})
assert 'full reference audits: 1' in (o/'rows.log').read_text() and 'full reference audits: 1' in (o/'publish.log').read_text()
(o/'results.json').write_text(json.dumps(report,indent=2)+'\n');print(json.dumps(report))
