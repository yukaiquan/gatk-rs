#!/usr/bin/env python3
"""Installed explicit insertion CLI on retained native merged artifacts only."""
import argparse,concurrent.futures,gzip,hashlib,json,pathlib,resource,signal,subprocess
import pysam
R=pathlib.Path(__file__).resolve().parents[1];p=argparse.ArgumentParser();p.add_argument('--bin',type=pathlib.Path,required=True);p.add_argument('--out',type=pathlib.Path,required=True);a=p.parse_args();B=a.bin.resolve();O=a.out.resolve();O.mkdir(parents=True,exist_ok=False)
F=R/'tests/work/simple-indel/insertion_single';C=R/'tests/work/simple-indel-check-final/insertion_single';M=json.loads((R/'native-gvcf-oracle/simple-indel-verification.json').read_text());case=next(c for c in M['cases'] if c['case']=='insertion_single')
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest();rows=lambda t:[l for l in t.splitlines() if not l.startswith('#')];checks=[];guards=[];queries=[];hashes={}
for n in ['ref.fa','A.g.vcf','B.g.vcf','original.g.vcf','original.vcf']:
 assert sha(F/n)==case['hashes'][n];hashes[str(F/n)]=sha(F/n)
def command(src,out,bundle=False,extra=(),ref=F/'ref.fa'):
 return [B,'GenotypeGVCFs','--rust-experimental','true','--rust-single-insertion','true','-R',ref,'-V',src,'-O',out]+(['--rust-output-bundle','CSI'] if bundle else ['--create-output-variant-index','false'])+list(extra)
def run(c,fault=False):
 def pre():signal.signal(signal.SIGXFSZ,signal.SIG_IGN);resource.setrlimit(resource.RLIMIT_FSIZE,(32,32))
 return subprocess.run(list(map(str,c)),cwd='/tmp',env={'PATH':''},capture_output=True,text=True,timeout=30,preexec_fn=pre if fault else None)
def clean():assert not list(O.rglob('.gatk-*'))
def query(out,expected):
 v=out/'final.vcf.gz';assert {p.name for p in out.iterdir()}=={'final.vcf.gz','final.vcf.gz.csi'};assert rows(gzip.decompress(v.read_bytes()).decode())==expected
 with pysam.TabixFile(str(v),index=str(v)+'.csi') as t:
  for lo,hi in [(0,1600),(450,451),(451,452),(900,1000)]:
   found=list(t.fetch('chr1',lo,hi));assert found==(expected if lo<=450<hi else []);queries.append(dict(output=out.name,start=lo,end=hi,count=len(found)))
for order in case['results']:
 for source_type,name in [('original','original.g.vcf'),('rust','merged.vcf')]:
  src=C/(order['order']+'.'+name);assert rows(src.read_text())==order['original_intermediate'];hashes[str(src)]=sha(src)
  # Lossless filename alias for the CLI gVCF suffix contract, never edit producer/records.
  inp=O/(order['order']+'-'+source_type+'.g.vcf');inp.write_bytes(src.read_bytes());assert sha(inp)==sha(src)
  for bundle in [False,True]:
   out=O/(order['order']+'-'+source_type+('-bundle' if bundle else '.vcf'));q=run(command(inp,out,bundle));assert q.returncode==0,q.stderr
   if bundle:query(out,order['original_final'])
   else:assert rows(out.read_text())==order['original_final']
   before={str(p):sha(p) for p in O.rglob('*') if p.is_file()};q=run(command(inp,out,bundle));assert q.returncode!=0 and before=={str(p):sha(p) for p in O.rglob('*') if p.is_file()};guards.append('existing-'+out.name)
   checks.append(dict(order=order['order'],producer=source_type,bundle=bundle,input_sha256=sha(src),complete_rows=order['original_final']))
src=O/'AB-original.g.vcf'
for label,extra in [('cohort',['--rust-cohort-size','4']),('three',['--rust-three-sample','true']),('indexed',['--rust-indexed-reference','true']),('input-CSI',['--rust-index-format','CSI']),('rust-pair',['--rust-input-mode','rust-pair']),('duplicate',['--rust-single-insertion','true']),('unknown',['--unknown','true'])]:
 out=O/(label+'.vcf');q=run(command(src,out,extra=extra));assert q.returncode!=0 and not out.exists();guards.append(label)
for label,remove in [('default-SNP','--rust-single-insertion'),('not-experimental','--rust-experimental')]:
 out=O/(label+'.vcf');c=command(src,out);i=c.index(remove);del c[i:i+2];q=run(c);assert q.returncode!=0 and not out.exists();guards.append(label)
for suffix in ['.vcf.gz','.g.vcf','']:
 out=O/('unsupported-output'+suffix);q=run(command(src,out));assert q.returncode!=0 and not out.exists();guards.append('output-'+suffix)
# Reuse the previous approved rejection copies; no new sites or biological input generation.
N=R/'tests/work/independent-insertion-complete'
for label in ['snp','long-insertion','repeat-anchor','deletion','missing-NON_REF','AD','PL','SB','MQ','unknown-INFO','late-bad','truncated','REF']:
 inp=N/(label+'.g.vcf');assert inp.exists();out=O/(label+'-bad-bundle');q=run(command(inp,out,True));assert q.returncode!=0 and not out.exists();clean();guards.append(label)
for bundle in [False,True]:
 out=O/('fault-bundle' if bundle else 'fault.vcf');q=run(command(src,out,bundle),True);assert q.returncode!=0 and not out.exists();clean();guards.append('write-failure-'+str(bundle))
for suffix in ['.idx','.tbi','.csi']:
 out=O/('side'+suffix+'.vcf');side=pathlib.Path(str(out)+suffix);side.write_text('keep');q=run(command(src,out));assert q.returncode!=0 and not out.exists() and side.read_text()=='keep';guards.append('sidecar-'+suffix)
out=O/'race'
with concurrent.futures.ThreadPoolExecutor(2) as pool:rs=list(pool.map(lambda _:run(command(src,out,True)),range(2)))
assert sorted(q.returncode==0 for q in rs)==[False,True];query(out,case['results'][0]['original_final']);clean();guards.append('bundle-race')
S=R/'tests/work/core-tail-final/covered_reference/order01/original.g.vcf';RF=R/'tests/work/core-acceptance-native/ref.fa';out=O/'old-SNP.vcf';c=command(S,out,ref=RF);i=c.index('--rust-single-insertion');del c[i:i+2];q=run(c);assert q.returncode==0,q.stderr;assert rows(out.read_text())==rows((S.parent/'original.vcf').read_text());guards.append('old-SNP-unchanged')
assert hashes=={p:sha(pathlib.Path(p)) for p in hashes}
(O/'results.json').write_text(json.dumps(dict(checks=checks,guards=guards,queries=queries,input_hashes=hashes,binary_sha256=sha(B),scope='one frozen insertion fixture; two orders/two schemas/two outputs',runtime_path=''),indent=2)+'\n');print('PASS',len(checks),'complete-row combinations',len(queries),'CSI queries',len(guards),'guards')
