"""Artificial six-ploid overlapping deletion/SNP final bundle: Rust writes; HTSlib only reads."""
import argparse, concurrent.futures, gzip, hashlib, json, os, subprocess
from pathlib import Path
import pysam
p=argparse.ArgumentParser(description=__doc__)
for n in ('final','baseline','binary','indexer','output'):p.add_argument('--'+n,type=Path,required=True)
a=p.parse_args();f=a.final.resolve();o=a.output.resolve();o.mkdir(exist_ok=False)
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
for row in json.loads((f/'results.json').read_text())['results']:assert sha(f/(row['order']+'.vcf'))==row['sha256']
saved=json.loads((f/'commands.json').read_text());commands=[]
orders=['SIXDEL-SPAN_SNP','SPAN_SNP-SIXDEL']
locked=json.loads((a.baseline/'results.json').read_text())['hashes']
for label in orders:assert sha(a.baseline/(label+'.final.vcf'))==locked[label+'.final.vcf']
def cmd(label,target,bundle=True):
 c=saved[label].copy()
 c[0]=str(a.binary.resolve());c[-1]=str(target)
 if bundle:c[1:1]=['--output-csi-bundle',str(a.indexer.resolve())]
 return c
def run(label,c):
 commands.append(c);q=subprocess.run(c,capture_output=True,text=True,env=os.environ|{'PATH':''});(o/(label+'.log')).write_text(q.stdout+q.stderr);return q
EOF=bytes.fromhex('1f8b08040000000000ff0600424302001b0003000000000000000000')
def canonical(t):
 out=[]
 for l in t.splitlines():
  if l.startswith('#'):continue
  c=l.split('\t');c[7]=';'.join(sorted(c[7].split(';')));out.append(c)
 return out
def check(target,label):
 assert sorted(x.name for x in target.iterdir())==['final.vcf.gz','final.vcf.gz.csi']
 v=target/'final.vcf.gz';raw=v.read_bytes();assert raw.endswith(EOF)
 text=gzip.decompress(raw);assert text==(f/(label+'.vcf')).read_bytes()
 assert canonical(text.decode())==canonical((a.baseline/(label+'.final.vcf')).read_text())
 with pysam.VariantFile(str(v)) as h:rs=list(h)
 assert len(rs)==2 and rs[0].ref=='TG' and rs[0].alts==('T',) and rs[1].alts==('C','*') and all(r.info['AN']==12 for r in rs)
 anchor=rs[0].pos;end=rs[0].stop;assert end==anchor+1 and rs[1].pos==end
 queries=[]
 with pysam.VariantFile(str(v)) as h:
  for pos in [536871811,536871812,anchor-1,anchor,end,end+1,536872312,536872313]:
   got=list(h.fetch('artificialHigh',pos-1,pos));expected=[r for r in rs if r.start<pos and r.stop>=pos]
   assert list(map(str,got))==list(map(str,expected));queries.append([pos,len(got)])
  assert list(map(str,h.fetch('artificialHigh',anchor-1,end)))==list(map(str,rs))
  assert list(map(str,h.fetch('artificialHigh',536871811,536872312)))==list(map(str,rs))
  queries.append(['anchor-through-deleted',2])
 return {'order':label,'whole_decoded_bytes_equal':True,'Broad_fields_equal':True,'queries':queries,'deletion_span_end':end,'star_only_records':0,'overlap_query_records':2,'EOF':True,'hashes':{x.name:sha(x) for x in target.iterdir()}}
def positive(label):
 t=o/label;q=run(label,cmd(label,t));assert q.returncode==0,q.stderr;assert 'full reference audits: 1' in q.stderr
 r=check(t,label);q=run(label+'-existing',cmd(label,t));assert q.returncode!=0 and r['hashes']=={x.name:sha(x) for x in t.iterdir()};return r
with concurrent.futures.ThreadPoolExecutor(max_workers=2) as pool:results=list(pool.map(positive,orders))
t=o/'race'
with concurrent.futures.ThreadPoolExecutor(max_workers=2) as pool:
 jobs=[pool.submit(run,'race-'+str(i),cmd(orders[0],t)) for i in range(2)];status=[j.result().returncode for j in jobs]
assert sum(s==0 for s in status)==1;check(t,orders[0])
neg={};jobs=[]
c=cmd(orders[0],o/'indexer-failure');c[2]='/bin/false';jobs.append(('indexer-failure',c))
c=cmd(orders[0],o/'late-input');bad=o/'bad.merged';bad.write_bytes(Path(c[-2]).read_bytes()[:-100]);c[-2]=str(bad);jobs.append(('late-input',c))
c=cmd(orders[0],o/'bad-bam-csi');bad=o/'bad.bam';bad.write_bytes(Path(c[8]).read_bytes());Path(str(bad)+'.csi').write_bytes(b'invalid');c[8]=str(bad);jobs.append(('bad-bam-csi',c))
with concurrent.futures.ThreadPoolExecutor(max_workers=2) as pool:
 qs=list(pool.map(lambda j:run(*j),jobs))
for (label,c),q in zip(jobs,qs):
 assert q.returncode!=0 and not Path(c[-1]).exists();neg[label]=q.stderr.strip()
assert not list(o.glob('.gatk-dev-csi-*'))
report={'results':results,'race_status':status,'negative':neg,'staging_residue':False,'PATH':'empty','HTSlib':pysam.__samtools_version__,'HTSlib_role':'read/query only','publication':'new directory atomic visibility, not power-loss durability','public_CLI_changed':False,'scientific_calculation_changed':False}
(o/'commands.json').write_text(json.dumps(commands,indent=2)+'\n');(o/'results.json').write_text(json.dumps(report,indent=2)+'\n');print(json.dumps(report))
