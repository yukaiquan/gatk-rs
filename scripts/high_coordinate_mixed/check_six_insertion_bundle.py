"""Read-only HTSlib checks of native insertion bundles; no oracle runtime inputs."""
import argparse, concurrent.futures, gzip, hashlib, json, os, subprocess
from pathlib import Path
import pysam
p=argparse.ArgumentParser(description=__doc__)
for n in ('plain','binary','indexer','output'):p.add_argument('--'+n,type=Path,required=True)
a=p.parse_args();plain=a.plain.resolve();out=a.output.resolve();out.mkdir(exist_ok=False)
commands={}; saved=json.loads((plain/'commands.json').read_text()); prior=json.loads((plain/'results.json').read_text())
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
def command(label,target,indexer=None):
 c=saved[label].copy();c[0]=str(a.binary.resolve());c[-1]=str(target)
 return c[:1]+['--output-csi-bundle',str(indexer or a.indexer.resolve())]+c[1:]
def run(label,c):
 commands[label]=c;q=subprocess.run(c,capture_output=True,text=True,env=os.environ|{'PATH':''});(out/(label+'.log')).write_text(q.stdout+q.stderr);return q
EOF=bytes.fromhex('1f8b08040000000000ff0600424302001b0003000000000000000000')
def inspect(target,expected):
 v=target/'final.vcf.gz';assert gzip.decompress(v.read_bytes())==expected
 assert v.read_bytes().endswith(EOF)
 with pysam.VariantFile(str(v)) as f:
  rows=list(f);assert len(rows)==1;r=rows[0];chrom=r.contig;pos=r.pos
  queries=[(pos-1,pos,1),(pos,pos+1,0),(pos-2,pos+2,1),(pos-2,pos-1,0)]
  counts=[len(list(f.fetch(chrom,l,h))) for l,h,_ in queries]
  assert counts==[q[2] for q in queries]
 return {'decoded_equal':True,'EOF':True,'query_counts':counts,'sha256':sha(v),'csi_sha256':sha(target/'final.vcf.gz.csi')}
def positive(r):
 label=r['order'];expected=(plain/(label+'.vcf')).read_bytes();assert hashlib.sha256(expected).hexdigest()==r['sha256']
 target=out/label;c=command(label,target);q=run(label,c);assert q.returncode==0,q.stderr
 assert 'full reference audits: 1' in q.stderr
 result=inspect(target,expected);before=[sha(x) for x in sorted(target.iterdir())]
 assert run(label+'-exists',c).returncode!=0
 assert before==[sha(x) for x in sorted(target.iterdir())]
 return dict(order=label,**result)
with concurrent.futures.ThreadPoolExecutor(max_workers=2) as pool:results=list(pool.map(positive,prior['results']))
label=prior['results'][0]['order'];target=out/'race';c=command(label,target)
with concurrent.futures.ThreadPoolExecutor(max_workers=2) as pool:
 race=list(pool.map(lambda n:run('race-'+str(n),c),range(2)))
assert sorted(q.returncode==0 for q in race)==[False,True]
inspect(target,(plain/(label+'.vcf')).read_bytes())
jobs=[]
for name in ('truncated','PL','false-source','wrong-bam','wrong-window'):
 old=saved[name];c=old[:1]+['--output-csi-bundle',str(a.indexer.resolve())]+old[1:];c[0]=str(a.binary.resolve());c[-1]=str(out/('bad-'+name));jobs.append((name,c))
# The current Rust example is not an indexer: it fails argument parsing, after staging.
jobs.append(('index-failure',command(label,out/'bad-index',a.binary.resolve())))
def negative(job):
 name,c=job;q=run(name,c);assert q.returncode!=0 and not Path(c[-1]).exists();return name,q.stderr.strip()
with concurrent.futures.ThreadPoolExecutor(max_workers=2) as pool:negative_results=dict(pool.map(negative,jobs))
assert not list(out.glob('.gatk-dev-csi-*'))
report={'orders':results,'race_successes':1,'negative':negative_results,'empty_PATH':True,'HTSlib':pysam.__samtools_version__,'staging_residue':False,'public_CLI_changed':False,'scientific_changes':False}
(out/'commands.json').write_text(json.dumps(commands,indent=2)+'\n');(out/'results.json').write_text(json.dumps(report,indent=2)+'\n');print(json.dumps(report))
