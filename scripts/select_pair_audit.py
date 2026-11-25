#!/usr/bin/env python3
"""Installed one-pass split: frozen final CSI input and existing synthetic indels."""
import argparse, concurrent.futures, gzip, hashlib, json, pathlib, re, resource, signal, subprocess
import pysam
R=pathlib.Path(__file__).resolve().parents[1]
p=argparse.ArgumentParser();p.add_argument('--bin',type=pathlib.Path,required=True);p.add_argument('--out',type=pathlib.Path,required=True);a=p.parse_args()
B=a.bin.resolve();O=a.out.resolve();O.mkdir(parents=True,exist_ok=False)
F=R/'tests/work/nonref-likelihoods/balanced24/ref.fa';D=R/'tests/work/region-bundle-installed-final';E=R/'tests/work/downstream-select-final'
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
checks=[];guards=[];hashes={}
def run(c,limit=False):
 def fault():
  signal.signal(signal.SIGXFSZ,signal.SIG_IGN);resource.setrlimit(resource.RLIMIT_FSIZE,(32,32))
 return subprocess.run(list(map(str,c)),cwd='/tmp',env={'PATH':''},capture_output=True,text=True,timeout=90,preexec_fn=fault if limit else None)
def cmd(src,out,ref=F,csi=True):return [B,'SelectVariants','-R',ref,'-V',src,'-O',out,'--rust-split-types','true']+(['--rust-output-bundle','CSI'] if csi else [])
def data(p):return gzip.decompress(p.read_bytes())
def clean():assert not list(O.rglob('.gatk-*'))
for order in ['SR','RS']:
 src=D/(order+'-final')/'final.vcf.gz'
 for f in [src,pathlib.Path(str(src)+'.csi'),F]:hashes[str(f)]=sha(f)
 for csi in [False,True]:
  out=O/f'{order}-{csi}';q=run(cmd(src,out,csi=csi));assert q.returncode==0,q.stderr
  for kind,n in [('SNP',1),('INDEL',0)]:
   v=out/(kind+'.vcf.gz');expected=E/f'{order}-{kind}.original.vcf';assert data(v)==expected.read_bytes(),(order,kind)
   if csi:
    with pysam.TabixFile(str(v),index=str(v)+'.csi') as t:
     if n:
      assert len(list(t.fetch('chr1',0,1600)))==n
      assert len(list(t.fetch('chr1',499,500)))==n
      assert list(t.fetch('chr1',1000,1100))==[]
     else:
      assert list(t.contigs)==[] and list(t.fetch())==[]
      try:list(t.fetch('chr1',0,1600));raise AssertionError('empty index unexpectedly names contig')
      except ValueError:pass
    if not n:
     oracle_index=O/(order+'.empty.oracle.csi');pysam.tabix_index(str(v),preset='vcf',csi=True,index=str(oracle_index))
     with pysam.TabixFile(str(v),index=str(oracle_index)) as t:
      assert list(t.contigs)==[] and list(t.fetch())==[]
      try:list(t.fetch('chr1',0,1600));raise AssertionError('oracle empty region')
      except ValueError:pass
   else:assert not pathlib.Path(str(v)+'.csi').exists()
   checks.append(dict(order=order,csi=csi,kind=kind,rows=n,decompressed_sha256=hashlib.sha256(data(v)).hexdigest()))
  before={f.name:sha(f) for f in out.iterdir()};q=run(cmd(src,out,csi=csi));assert q.returncode!=0 and before=={f.name:sha(f) for f in out.iterdir()};guards.append('existing-'+out.name)
# An existing approved final VCF, not caller-generated or re-labelled gVCF.
I=R/'tests/work/indel-workflow-verified/plain-whole/original.vcf.gz';RF=I.parent.parent/'ref.fa';J=R/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar'
assert sha(J)=='882e180707e0e6887885853fc486fa54098620fe9a80bdcdaaa655c7e3861365'
for f in [I,RF]:hashes[str(f)]=sha(f)
out=O/'indel-positive';q=run(cmd(I,out,RF));assert q.returncode==0,q.stderr
for kind in ['SNP','INDEL']:
 oracle=O/(kind+'.original.vcf')
 q=subprocess.run(['java','-XX:-UsePerfData','-Xmx512m','-jar',str(J),'SelectVariants','-R',str(RF),'-V',str(I),'-O',str(oracle),'-select-type',kind,'-OVI','false','--add-output-vcf-command-line','false'],capture_output=True,text=True,timeout=90)
 assert q.returncode==0,q.stderr
 v=out/(kind+'.vcf.gz');assert data(v)==oracle.read_bytes(),kind
 rows=[l for l in oracle.read_text().splitlines() if not l.startswith('#')];assert rows
 with pysam.TabixFile(str(v),index=str(v)+'.csi') as t:assert list(t.fetch('chr1',0,200))==rows
 checks.append(dict(case='indel-positive',kind=kind,rows=len(rows),decompressed_sha256=hashlib.sha256(data(v)).hexdigest()))
src=D/'SR-final/final.vcf.gz';base=data(src).decode()
last=[l for l in base.splitlines() if not l.startswith('#')][0]
for label,text in [('late-bad',base+'broken\n'),('dictionary',base.replace('length=1600','length=1601')),('index-after-output',base+last.replace('chr1\t500\t','chr1\t400\t')+'\n')]:
 inp=O/(label+'.vcf');inp.write_text(text);out=O/(label+'-out');q=run(cmd(inp,out));assert q.returncode!=0 and not out.exists();clean();guards.append(label)
for label,extra in [('unknown',['-L','chr1']),('duplicate',['-R',str(F)]),('bad-mode',['--rust-output-bundle','TBI'])]:
 out=O/(label+'-out');c=cmd(src,out,csi=False)+extra;q=run(c);assert q.returncode!=0 and not out.exists();guards.append(label)
for label,target in [('existing-file',O/'file'),('existing-link',O/'link')]:
 if label=='existing-file':target.write_text('keep')
 else:target.symlink_to(O/'absent')
 q=run(cmd(src,target));assert q.returncode!=0;guards.append(label)
assert (O/'file').read_text()=='keep' and (O/'link').is_symlink()
out=O/'write-fault';q=run(cmd(src,out),True);assert q.returncode!=0 and not out.exists();clean();guards.append('ordinary-write-failure')
# Later BGZF corruption must not publish either output.
bad=O/'bad.vcf.gz';buf=bytearray(src.read_bytes());buf[-36]^=1;bad.write_bytes(buf);pathlib.Path(str(bad)+'.csi').write_bytes(pathlib.Path(str(src)+'.csi').read_bytes());out=O/'bad-bgzf';q=run(cmd(bad,out));assert q.returncode!=0 and not out.exists();clean();guards.append('late-bgzf-corruption')
# Preserve full reference identity checks, including M5.
ref=O/'bad-m5.fa';ref.write_bytes(F.read_bytes());pathlib.Path(str(ref)+'.fai').write_bytes(pathlib.Path(str(F)+'.fai').read_bytes())
dictionary=F.with_suffix('.dict').read_text();assert 'M5:' in dictionary
ref.with_suffix('.dict').write_text(re.sub(r'M5:[0-9a-fA-F]{32}', 'M5:'+'0'*32,dictionary))
out=O/'bad-m5';q=run(cmd(src,out,ref));assert q.returncode!=0 and not out.exists();clean();guards.append('reference-M5')
copy=O/'bad-index.vcf.gz';copy.write_bytes(src.read_bytes());pathlib.Path(str(copy)+'.csi').write_bytes(b'broken')
out=O/'bad-index';q=run(cmd(copy,out));assert q.returncode!=0 and not out.exists();clean();guards.append('bad-CSI')
# Verify raw metadata passthrough remains exactly the old mode, not silently canonicalized.
raw=R/'tests/work/indel-workflow-verified/input.vcf';out=O/'raw-old-mode';q=run(cmd(raw,out,RF));assert q.returncode==0,q.stderr
for kind in ['SNP','INDEL']:
 old=O/(kind+'.old.vcf.gz');q=run([B,'SelectVariants','-R',RF,'-V',raw,'-O',old,'-select-type',kind,'--rust-stream-output','true','-OVI','false','--add-output-vcf-command-line','false']);assert q.returncode==0,q.stderr
 assert data(old)==data(out/(kind+'.vcf.gz'));guards.append('old-mode-identical-'+kind)
out=O/'race'
with concurrent.futures.ThreadPoolExecutor(2) as pool:rs=list(pool.map(lambda _:run(cmd(src,out)),range(2)))
assert sorted(q.returncode==0 for q in rs)==[False,True];assert data(out/'SNP.vcf.gz')==(E/'SR-SNP.original.vcf').read_bytes();assert len(list(out.iterdir()))==4;clean();guards.append('concurrent-one-winner')
assert hashes=={p:sha(pathlib.Path(p)) for p in hashes}
(O/'results.json').write_text(json.dumps(dict(checks=checks,guards=guards,input_hashes=hashes,binary_sha256=sha(B),runtime_path='',scope='one source scan; optional indices each read one new output'),indent=2)+'\n')
print('PASS',len(checks),'complete-byte comparisons',len(guards),'guards')
