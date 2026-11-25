#!/usr/bin/env python3
"""Real official standalone bcftools argv; saved approved positive single-window inputs."""
import argparse,gzip,hashlib,json,pathlib,subprocess
R=pathlib.Path(__file__).resolve().parents[1];p=argparse.ArgumentParser();p.add_argument('--out',type=pathlib.Path,required=True);p.add_argument('--expect-reject',action='store_true');a=p.parse_args();O=a.out.resolve();O.mkdir(parents=True,exist_ok=False)
B=R/'target/debug/gatkrs';BC=R/'upstream/bcftools-1.21/bcftools';D=R/'tests/work/core-region-input-v3';F=R/'tests/work/nonref-likelihoods/balanced24/ref.fa';J=R/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar';oracle=json.loads((R/'docs/core-region-input-results.json').read_text());sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
def rows(p):return [l for l in p.read_text().splitlines() if not l.startswith('#')]
def run(c):return subprocess.run(list(map(str,c)),capture_output=True,text=True,timeout=180,cwd=R,env={'PATH':''} if c[0]==B else None)
def ok(c):
 q=run(c);assert q.returncode==0,(c,q.stderr[-4000:]);return q.stdout
version=ok([BC,'--version']);assert version.startswith('bcftools 1.21\nUsing htslib 1.21\n')
assert sha(F)==oracle['input_hashes'][str(F)] and sha(J)==oracle['input_hashes'][str(J)]
sources=[D/f'source{i}.g.vcf.gz' for i in range(2)];originals=[R/'tests/work/isolated-snp-gvcf-v1/balanced24/original.g.vcf',R/'tests/work/reference-only-bam/depth3q30/GVCF.vcf']
for z,s in zip(sources,originals):assert hashlib.sha256(gzip.decompress(z.read_bytes())).hexdigest()==oracle['input_hashes'][str(s)]
locked={str(p):sha(p) for p in [F,J,*sources,*originals]};extractions=[];checks=[];guards=[]
def merge(inputs,out):return [B,'CombineGVCFs','--rust-experimental','true','--rust-region-input','true','-R',F,'-V',inputs[0],'-V',inputs[1],'-O',out,'--create-output-variant-index','false']
def genotype(source,out):return [B,'GenotypeGVCFs','--rust-experimental','true','--rust-indexed-reference','true','-R',F,'-V',source,'-O',out,'--create-output-variant-index','false']
for threads in ([2] if a.expect_reject else [0,1,2,4,64]):
 d=O/f'threads{threads}';d.mkdir();extracted=[]
 for i,source in enumerate(sources):
  out=d/f'sample{i}.gvcf';inp=source.relative_to(R) if threads==1 else source;dest=out.relative_to(R) if threads==1 else out
  argv=[BC,'view','--threads',str(threads),'-r','chr1:450-550','-Ov',inp,'-o',dest];ok(argv);assert rows(out)==oracle['extraction'][i]['rows'];extracted.append(out)
  extra=[l for l in out.read_text().splitlines() if l.startswith('##bcftools_')];extractions.append(dict(argv=list(map(str,argv)),headers=extra,rows=rows(out),sha256=sha(out)))
 for order,inputs in [('SR',extracted),('RS',extracted[::-1])]:
  out=d/(order+'.rust.g.vcf');q=run(merge(inputs,out))
  if a.expect_reject:
   assert q.returncode!=0 and not out.exists();checks.append(dict(order=order,error=q.stderr.strip()));continue
  assert q.returncode==0,q.stderr;expected=next(c for c in oracle['cases'] if c['order']==order);assert rows(out)==expected['merged_rows'];final=d/(order+'.rust.vcf');ok(genotype(out,final));assert rows(final)==expected['final_rows']
  gold=d/(order+'.original.g.vcf');gf=d/(order+'.original.vcf')
  ok(['java','-XX:-UsePerfData','-Xmx512m','-jar',J,'CombineGVCFs','-R',F,'-V',inputs[0],'-V',inputs[1],'-O',gold,'--create-output-variant-index','false'])
  ok(['java','-XX:-UsePerfData','-Xmx512m','-jar',J,'GenotypeGVCFs','-R',F,'-V',gold,'-O',gf,'--create-output-variant-index','false'])
  assert rows(out)==rows(gold) and rows(final)==rows(gf)
  direct=d/(order+'.from-original.vcf');ok(genotype(gold,direct));assert rows(direct)==rows(gf)
  checks.append(dict(threads=threads,order=order,merged_rows=rows(out),final_rows=rows(final),original_merged_headers=[l for l in gold.read_text().splitlines() if l.startswith('##bcftools_')]))
  for cmd,path in [(merge(inputs,out),out),(genotype(out,final),final)]:
   before=path.read_bytes();q=run(cmd);assert q.returncode!=0 and path.read_bytes()==before;guards.append('overwrite-'+str(path))
if not a.expect_reject:
 inputs=[O/'threads2'/f'sample{i}.gvcf' for i in range(2)];text=inputs[0].read_text()
 changes={'version':text.replace('1.21+htslib-1.21','1.22+htslib-1.21'),'threads-negative':text.replace('--threads 2','--threads -1'),'threads-text':text.replace('--threads 2','--threads many'),'threads-over':text.replace('--threads 2','--threads 65'),'unknown-option':text.replace('view --threads','view --unknown --threads'),'duplicate-option':text.replace('--threads 2','--threads 2 --threads 2'),'late-record':text+'broken\n','duplicate-version':text.replace('#CHROM','##bcftools_viewVersion=1.21 (pysam)+htslib-1.21\n#CHROM'),'path-metachar':text.replace('sample0.gvcf','sample0;bad.gvcf')}
 for name,value in changes.items():
  d=O/name;d.mkdir();src=d/'input.gvcf';src.write_text(value);out=d/'new.g.vcf';q=run(merge([src,inputs[1]],out));assert q.returncode!=0 and set(d.iterdir())=={src},(name,q.stderr);guards.append(dict(case=name,error=q.stderr.strip()))
 # Genuine path-with-space output is measured, not hand-forged. Ambiguous text is refused.
 space=O/'with space.gvcf';ok([BC,'view','--threads','2','-r','chr1:450-550','-Ov',sources[0],'-o',space]);assert rows(space)==oracle['extraction'][0]['rows'];dest=O/'space.g.vcf';q=run(merge([space,inputs[1]],dest));assert q.returncode!=0 and not dest.exists();guards.append(dict(case='real-space-path',headers=[l for l in space.read_text().splitlines() if l.startswith('##bcftools_')],error=q.stderr.strip()))
 # The independently merged original input must receive the same metadata checks.
 original=O/'threads2/SR.original.g.vcf';ot=original.read_text()
 for name,value in [('unknown-version',ot.replace('1.21+htslib-1.21','9.99+htslib-1.21')),('unknown-argv',ot.replace('view --threads','view --unknown --threads')),('duplicate-version',ot.replace('#CHROM','##bcftools_viewVersion=1.21 (pysam)+htslib-1.21\n#CHROM')),('late',ot+'broken\n')]:
  d=O/('genotype-'+name);d.mkdir();source=d/'input.g.vcf';source.write_text(value);dest=d/'new.vcf';q=run(genotype(source,dest));assert q.returncode!=0 and set(d.iterdir())=={source};guards.append(dict(case='genotype-'+name,error=q.stderr.strip()))
 # Empty, truly executed extraction is unsupported; no records are fabricated.
 empty=[]
 for i,source in enumerate(sources):
  dest=O/f'empty{i}.gvcf';ok([BC,'view','--threads','2','-r','chr1:1-20','-Ov',source,'-o',dest]);assert rows(dest)==[];empty.append(dest)
 dest=O/'empty.g.vcf';q=run(merge(empty,dest));assert q.returncode!=0 and not dest.exists();guards.append('empty-region')
 for tool in ['merge','genotype']:
  dest=O/(tool+'-race.g.vcf' if tool=='merge' else tool+'-race.vcf');cmd=merge(inputs,dest) if tool=='merge' else genotype(original,dest)
  jobs=[subprocess.Popen(list(map(str,cmd)),stdout=subprocess.PIPE,stderr=subprocess.PIPE,env={'PATH':''}) for _ in range(2)]
  for job in jobs:job.communicate(timeout=30)
  assert sorted(j.returncode for j in jobs)==[0,2];assert rows(dest)==oracle['cases'][0]['merged_rows' if tool=='merge' else 'final_rows'];guards.append(tool+'-race')
  for suffix in ['.tbi','.csi','.idx']:
   dest=O/(tool+suffix+'.g.vcf' if tool=='merge' else tool+suffix+'.vcf');side=pathlib.Path(str(dest)+suffix);side.write_text('keep');cmd=merge(inputs,dest) if tool=='merge' else genotype(original,dest);q=run(cmd);assert q.returncode!=0 and not dest.exists() and side.read_text()=='keep';guards.append(tool+suffix)
 # Existing admitted pysam inputs still work; no new flat/zero cases are created.
 old=[D/f'extracted{i}.gvcf' for i in range(2)]
 for order,x in [('SR',old),('RS',old[::-1])]:
  dest=O/(order+'.pysam.g.vcf');ok(merge(x,dest));final=O/(order+'.pysam.vcf');ok(genotype(dest,final));e=next(c for c in oracle['cases'] if c['order']==order);assert rows(dest)==e['merged_rows'] and rows(final)==e['final_rows'];guards.append('old-pysam-'+order)
assert locked=={p:sha(pathlib.Path(p)) for p in locked}
report=dict(bcftools_version=version,bcftools_binary_sha256=sha(BC),build_source=json.loads((R/'tests/work/bcftools-standalone-source.json').read_text()),input_hashes=locked,extractions=extractions,checks=checks,guards=guards,baseline_rejection=a.expect_reject,new_BAM_or_caller=False)
(O/'results.json').write_text(json.dumps(report,indent=2)+'\n');print('PASS',len(checks),'checks',len(guards),'guards')
