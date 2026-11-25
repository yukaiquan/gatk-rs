#!/usr/bin/env python3
"""Frozen native dual-contributor insertion -> installed Combine -> separate Genotype + CSI."""
import argparse,concurrent.futures,gzip,hashlib,json,pathlib,resource,signal,subprocess
import pysam
R=pathlib.Path(__file__).resolve().parents[1];p=argparse.ArgumentParser();p.add_argument('--bin',type=pathlib.Path,required=True);p.add_argument('--out',type=pathlib.Path,required=True);a=p.parse_args();B=a.bin.resolve();O=a.out.resolve();O.mkdir(parents=True,exist_ok=False)
F=R/'tests/work/simple-indel/insertion_dual';M=json.loads((R/'native-gvcf-oracle/simple-indel-verification.json').read_text());case=next(c for c in M['cases'] if c['case']=='insertion_dual');sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest();rows=lambda t:[l for l in t.splitlines() if not l.startswith('#')];hashes={};checks=[];guards=[];queries=[]
for n in ['ref.fa','A.g.vcf','B.g.vcf','original.g.vcf','original.vcf']:
 assert sha(F/n)==case['hashes'][n];hashes[str(F/n)]=sha(F/n)
def merge(out,inputs=None,extra=()):return [B,'CombineGVCFs','--rust-experimental','true','--rust-single-insertion','true','-R',F/'ref.fa',*sum((['-V',v] for v in (inputs or [F/'A.g.vcf',F/'B.g.vcf'])),[]),'-O',out,'--create-output-variant-index','false',*extra]
def run(c,fault=False):
 def pre():signal.signal(signal.SIGXFSZ,signal.SIG_IGN);resource.setrlimit(resource.RLIMIT_FSIZE,(32,32))
 return subprocess.run(list(map(str,c)),cwd='/tmp',env={'PATH':''},capture_output=True,text=True,timeout=30,preexec_fn=pre if fault else None)
def clean():assert not list(O.rglob('.gatk-*'))
for order in case['results']:
 label=order['order'];merged=O/(label+'.g.vcf');q=run(merge(merged,[F/(s+'.g.vcf') for s in label]));assert q.returncode==0,q.stderr;assert rows(merged.read_text())==order['original_intermediate'];assert '##source=gatk-rust-native-combine-dev' in merged.read_text()
 out=O/(label+'-final');q=run([B,'GenotypeGVCFs','--rust-experimental','true','--rust-single-insertion','true','-R',F/'ref.fa','-V',merged,'-O',out,'--rust-output-bundle','CSI']);assert q.returncode==0,q.stderr
 v=out/'final.vcf.gz';actual=rows(gzip.decompress(v.read_bytes()).decode());assert actual==order['original_final'];assert {p.name for p in out.iterdir()}=={'final.vcf.gz','final.vcf.gz.csi'}
 with pysam.TabixFile(str(v),index=str(v)+'.csi') as t:
  for lo,hi in [(0,1600),(450,451),(451,452),(900,1000)]:
   found=list(t.fetch('chr1',lo,hi));assert found==(actual if lo<=450<hi else []);queries.append(dict(order=label,start=lo,end=hi,count=len(found)))
 before=sha(merged);q=run(merge(merged));assert q.returncode!=0 and sha(merged)==before;guards.append('existing-'+label)
 checks.append(dict(order=label,merged_rows=rows(merged.read_text()),final_rows=actual,merged_sha256=sha(merged)))
def reject(label,c,fault=False):
 before={str(p):sha(p) for p in O.rglob('*') if p.is_file()};q=run(c,fault);assert q.returncode!=0,(label,q.stderr);assert before=={str(p):sha(p) for p in O.rglob('*') if p.is_file()};clean();guards.append(dict(case=label,error=q.stderr.strip()))
for label,extra in [('region',['--rust-region-input','true']),('cohort',['--rust-cohort-size','4']),('three',['--rust-three-sample','true']),('CSI-input',['--rust-index-format','CSI']),('rust-pair',['--rust-input-mode','rust-pair']),('bundle',['--rust-output-bundle','CSI']),('duplicate',['--rust-single-insertion','true']),('unknown',['--unknown','true'])]:reject(label,merge(O/(label+'.g.vcf'),extra=extra))
for flag in ['--rust-single-insertion','--rust-experimental']:
 c=merge(O/(flag+'.g.vcf'));i=c.index(flag);del c[i:i+2];reject('missing-'+flag,c)
reject('compressed-output',merge(O/'compressed.g.vcf.gz'))
reject('compressed-input',merge(O/'compressed-input.g.vcf',[F/'A.g.vcf.gz',F/'B.g.vcf']))
reject('extra-source',merge(O/'extra-source.g.vcf',[F/'A.g.vcf',F/'B.g.vcf',F/'A.g.vcf']))
# Existing independent single-sample negative copies, not a new caller or multi-site exercise.
N=R/'tests/work/simple-indel-check-final/negative'
for label in ['two-bases','repeat-anchor','missing-sb','unknown','late-corruption']:
 inp=N/(label+'.g.vcf');assert inp.exists();reject(label,merge(O/(label+'.g.vcf'),[inp,F/'B.g.vcf']))
# Explicit unknown source copy; original bytes never edited.
p=O/'unknown-source.g.vcf';original=(F/'A.g.vcf').read_text();changed=original.replace('##source=HaplotypeCaller','##source=unknown');assert changed!=original;p.write_text(changed);reject('unknown-source',merge(O/'source-out.g.vcf',[p,F/'B.g.vcf']))
reject('write-failure',merge(O/'fault.g.vcf'),True)
for suffix in ['.idx','.tbi','.csi']:
 out=O/('side'+suffix+'.g.vcf');pathlib.Path(str(out)+suffix).write_text('keep');reject('sidecar'+suffix,merge(out))
out=O/'race.g.vcf'
with concurrent.futures.ThreadPoolExecutor(2) as pool:qs=list(pool.map(lambda _:run(merge(out)),range(2)))
assert sorted(q.returncode==0 for q in qs)==[False,True];assert rows(out.read_text())==case['results'][0]['original_intermediate'];clean();guards.append('one-race-winner')
deletion=R/'tests/work/simple-indel/deletion_single'
del_manifest=next(c for c in M['cases'] if c['case']=='deletion_single')
for n in ['A.g.vcf','B.g.vcf']:assert sha(deletion/n)==del_manifest['hashes'][n]
reject('saved-deletion',merge(O/'deletion.g.vcf',[deletion/'A.g.vcf',deletion/'B.g.vcf']))
old=R/'tests/work/core-acceptance-native';old_out=O/'old-SNP.g.vcf'
c=merge(old_out,[old/'A.g.vcf',old/'B.g.vcf']);i=c.index('--rust-single-insertion');del c[i:i+2];c[c.index('-R')+1]=old/'ref.fa'
q=run(c);assert q.returncode==0,q.stderr
expected=R/'tests/work/core-tail-final/covered_reference/order01/original.g.vcf';assert rows(old_out.read_text())==rows(expected.read_text());guards.append('old-SNP-unchanged')
# Independently consume the saved original and native merged files, not only this run's merge.
C=R/'tests/work/simple-indel-check-final/insertion_dual'
for order in case['results']:
 for kind in ['original.g.vcf','merged.vcf']:
  source=C/(order['order']+'.'+kind);assert rows(source.read_text())==order['original_intermediate'];hashes[str(source)]=sha(source)
  if kind=='merged.vcf':
   alias=O/(order['order']+'-saved-native.g.vcf');alias.write_bytes(source.read_bytes());assert sha(alias)==sha(source);source=alias
  out=O/(order['order']+'-'+kind+'.final.vcf')
  c=[B,'GenotypeGVCFs','--rust-experimental','true','--rust-single-insertion','true','-R',F/'ref.fa','-V',source,'-O',out,'--create-output-variant-index','false']
  q=run(c);assert q.returncode==0,q.stderr;assert rows(out.read_text())==order['original_final'];guards.append('saved-'+order['order']+'-'+kind)
# Existing negative merged inputs prove neither disjoint selector falls back on malformed evidence.
N=R/'tests/work/dual-insertion-independent'
for label in ['missing-second-AD','second-SB','second-PL','added-MIN_DP','AD','PL','SB','MQ','late-bad','truncated','unknown-INFO']:
 source=N/(label+'.g.vcf');assert source.exists()
 c=[B,'GenotypeGVCFs','--rust-experimental','true','--rust-single-insertion','true','-R',F/'ref.fa','-V',source,'-O',O/(label+'-rejected.vcf'),'--create-output-variant-index','false']
 reject('genotype-'+label,c)
source=O/'AB.g.vcf'
c=[B,'GenotypeGVCFs','--rust-experimental','true','-R',F/'ref.fa','-V',source,'-O',O/'default-refused.vcf','--create-output-variant-index','false']
reject('genotype-default-still-refuses',c)
c=[B,'GenotypeGVCFs','--rust-experimental','true','--rust-single-insertion','true','-R',F/'ref.fa','-V',source,'-O',O/'fault-final','--rust-output-bundle','CSI']
reject('genotype-bundle-write-failure',c,True)
assert hashes=={p:sha(pathlib.Path(p)) for p in hashes}
(O/'results.json').write_text(json.dumps(dict(checks=checks,guards=guards,queries=queries,input_hashes=hashes,binary_sha256=sha(B),runtime_path='',scope='one frozen dual-contributor insertion fixture; two independent installed process chains, two input orders'),indent=2)+'\n');print('PASS',len(checks),'installed chains',len(queries),'CSI queries',len(guards),'guards')
