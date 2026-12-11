"""Compare real Rust/Broad Caller outputs; oracle is never a Rust input."""
import argparse, concurrent.futures, gzip, hashlib, json, os, subprocess
from pathlib import Path
import pysam
p=argparse.ArgumentParser()
for n in ('fixture','oracle','bin-dir','indexer','output'): p.add_argument('--'+n,type=Path,required=True)
a=p.parse_args(); f=a.fixture.resolve(); o=a.oracle.resolve(); b=a.bin_dir.resolve(); out=a.output.resolve()
def sha(path):
 with path.open('rb') as h: return hashlib.file_digest(h,'sha256').hexdigest()
m=json.loads((o/'manifest.json').read_text())
for name,value in m['reference'].items(): assert sha(f/name)==value
for name,value in m['files'].items(): assert sha(o/name)==value
out.mkdir(exist_ok=False); commands=[]
def run(exe,bam,target,label,bundle=False,indexer=None):
 cmd=[str(b/exe)]+(['--output-csi-bundle',str(indexer or a.indexer.resolve())] if bundle else [])+[str(f/'ref.fa'),str(bam),'artificialHigh:536871312-536872312',str(target)]
 commands.append(cmd);r=subprocess.run(cmd,capture_output=True,text=True,env=os.environ|{'PATH':''});(out/(label+'.log')).write_text(r.stdout+r.stderr);return r
exe='check_absolute_hexaploid_dosage_dev';bam=o/'DOSE2.bam'
rows=lambda s:[x for x in s.splitlines() if not x.startswith('#')]
def positive(spec):
 label,tool,raw,oracle,bundle=spec;target=out/label;r=run(tool,raw,target,label,bundle);assert r.returncode==0,r.stderr;assert 'full reference audits: 1' in r.stderr
 path=target/'sample.g.vcf.gz' if bundle else target
 text=gzip.decompress(path.read_bytes()).decode() if bundle else path.read_text()
 assert rows(text)==rows(oracle.read_text())
 if bundle:
  assert path.read_bytes().endswith(bytes.fromhex('1f8b08040000000000ff0600424302001b0003000000000000000000'))
  with pysam.VariantFile(str(path)) as h: recs=list(h);assert list(h.header.samples)==['DOSE2']
  ranges={(536871311,536871311),(536872313,536872313),(536871312,536872312),(536871750,536871850)}
  for x in recs:
   for pos in (x.pos-1,x.pos,x.stop,x.stop+1): ranges.add((pos,pos))
   ranges.add((x.stop-1,x.stop+1))
  with pysam.VariantFile(str(path)) as h:
   for lo,hi in ranges: assert [str(x) for x in h.fetch('artificialHigh',lo-1,hi)]==[str(x) for x in recs if x.pos<=hi and x.stop>=lo]
  before={x.name:sha(x) for x in target.iterdir()};r=run(tool,raw,target,label+'-exists',True);assert r.returncode!=0 and before=={x.name:sha(x) for x in target.iterdir()}
  return {'label':label,'rows':len(recs),'queries':len(ranges),'bytes':text.encode(),'hashes':before}
 return {'label':label,'rows':len(rows(text)),'bytes':text.encode(),'sha256':sha(path)}
specs=[('new-plain',exe,bam,o/'broad.g.vcf',False),('new-bundle',exe,bam,o/'broad.g.vcf',True),('old-balanced','check_absolute_hexaploid_two_dev',f/'TWO.bam',f/'TWO-full.g.vcf',False)]
with concurrent.futures.ThreadPoolExecutor(max_workers=3) as pool: results=list(pool.map(positive,specs))
assert results[0]['bytes']==results[1]['bytes']
for r in results: del r['bytes']
def negative(spec):
 label,tool,raw,bundle,indexer=spec;target=out/label;r=run(tool,raw,target,label,bundle,indexer);assert r.returncode!=0 and not target.exists();return label,r.stderr.strip()
with concurrent.futures.ThreadPoolExecutor(max_workers=3) as pool:
 neg=dict(pool.map(negative,[('old-rejects-dosage','check_absolute_hexaploid_two_dev',bam,False,None),('new-rejects-balanced',exe,f/'TWO.bam',False,None),('index-failure',exe,bam,True,Path('/bin/false'))]))
assert 'balanced SNP dosage' in neg['old-rejects-dosage']
assert 'two ALT copies' in neg['new-rejects-balanced']
assert 'native CSI index stage failed' in neg['index-failure']
assert not list(out.glob('.gatk-dev-csi-*'))
report={'results':results,'negatives':neg,'one_reference_audit_per_positive':True,'plain_bundle_bytes_equal':True,'Broad_all_data_rows_equal':True,'public_CLI_changed':False,'new_contributor_downstream_verified':False,'HTSlib':'read-only END overlap queries','PATH':'empty'}
(out/'results.json').write_text(json.dumps(report,indent=2)+'\n');(out/'commands.json').write_text(json.dumps(commands,indent=2)+'\n');print(json.dumps(report))
