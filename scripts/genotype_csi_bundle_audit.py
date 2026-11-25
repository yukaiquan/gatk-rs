#!/usr/bin/env python3
"""Installed atomic CSI output, frozen native short-reference gVCFs only."""
import argparse,gzip,hashlib,json,pathlib,subprocess,signal,resource
import pysam
R=pathlib.Path(__file__).resolve().parents[1];p=argparse.ArgumentParser();p.add_argument('--bin',required=True,type=pathlib.Path);p.add_argument('--out',required=True,type=pathlib.Path);a=p.parse_args();B=a.bin.resolve();O=a.out.resolve();O.mkdir(parents=True,exist_ok=False)
rows=lambda t:[l for l in t.splitlines() if not l.startswith('#')];sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest();checks=[];guards=[]
def run(c,pre=None):return subprocess.run(list(map(str,c)),cwd='/tmp',env={'PATH':''},capture_output=True,text=True,preexec_fn=pre)
def cmd(ref,src,out,csi=False):return [B,'GenotypeGVCFs','--rust-experimental','true','--rust-indexed-reference','true','--rust-output-bundle','CSI','-R',ref,'-V',src,'-O',out]+(['--rust-index-format','CSI'] if csi else [])
def no_stage(d):assert not list(d.glob('.gatk-workflow-stage-*'))
def verify(out,expected):
 assert sorted(p.name for p in out.iterdir())==['final.vcf.gz','final.vcf.gz.csi']
 assert rows(gzip.decompress((out/'final.vcf.gz').read_bytes()).decode())==expected
 f=expected[0].split('\t');pos=int(f[1])
 with pysam.TabixFile(str(out/'final.vcf.gz'),index=str(out/'final.vcf.gz.csi')) as t:
  assert list(t.fetch(f[0],pos-1,pos))==expected
  assert list(t.fetch(f[0],0,1))==[]
jobs=[];D=R/'tests/work/native-strands';m=json.loads((D/'verification.json').read_text())
for c in m['cases']:
 d=D/c['case']
 for f in ['ref.fa','original.g.vcf','original.vcf']:assert sha(d/f)==c['input_hashes'][f]
 jobs.append((c['case'],d/'ref.fa',d/'original.g.vcf',rows((d/'original.vcf').read_text())))
m=json.loads((R/'docs/core-region-input-results.json').read_text());ref=R/'tests/work/nonref-likelihoods/balanced24/ref.fa';assert sha(ref)==m['input_hashes'][str(ref)]
for c in m['cases']:
 for mode,src in [('original',R/'tests/work/core-region-input-v3'/(c['order']+'.original.g.vcf')),('rust',R/'tests/work/combine-region-v3'/(c['order']+'.g.vcf'))]:
  assert rows(src.read_text())==c['merged_rows'];jobs.append((mode+'-'+c['order'],ref,src,c['final_rows']))
for name,ref,src,expected in jobs:
 d=O/name;d.mkdir()
 for transport in ['plain','TBI','CSI']:
  inp=src
  if transport!='plain':
   inp=d/(transport+'.g.vcf.gz');pysam.tabix_compress(str(src),str(inp));assert gzip.decompress(inp.read_bytes())==src.read_bytes()
   q=run([B,'IndexFeatureFile','-I',inp]+(['--rust-index-format','CSI'] if transport=='CSI' else []));assert q.returncode==0,q.stderr
  out=d/(transport+'-bundle');q=run(cmd(ref,inp,out,transport=='CSI'));assert q.returncode==0,(name,transport,q.stderr);verify(out,expected);no_stage(d)
  before={p.name:sha(p) for p in out.iterdir()};q=run(cmd(ref,inp,out,transport=='CSI'));assert q.returncode!=0 and before=={p.name:sha(p) for p in out.iterdir()};no_stage(d);guards.append(name+transport+'-existing')
  checks.append({'case':name,'input_transport':transport,'complete_final_rows':expected,'input_sha256':sha(src)})
ref=D/'mixed/ref.fa';src=D/'mixed/original.g.vcf';expected=rows((D/'mixed/original.vcf').read_text())
for name,extra in [('no-index-false',['--create-output-variant-index','false']),('no-index-true',['--create-output-variant-index','true']),('three',['--rust-three-sample','true']),('cohort',['--rust-cohort-size','4']),('rust-pair',['--rust-input-mode','rust-pair']),('duplicate',['--rust-output-bundle','CSI']),('input-csi-plain',['--rust-index-format','CSI'])]:
 out=O/name;q=run(cmd(ref,src,out)+extra);assert q.returncode!=0 and not out.exists();guards.append(name);no_stage(O)
out=O/'empty';out.mkdir();q=run(cmd(ref,src,out));assert q.returncode!=0 and not list(out.iterdir());guards.append('empty-directory')
out=O/'existing-file';out.write_bytes(b'keep');q=run(cmd(ref,src,out));assert q.returncode!=0 and out.read_bytes()==b'keep';guards.append('existing-file')
link=O/'existing-link';link.symlink_to(out);q=run(cmd(ref,src,link));assert q.returncode!=0 and link.is_symlink() and out.read_bytes()==b'keep';guards.append('existing-symlink');no_stage(O)
# Ordinary file write failure must not publish a directory.
def limited():signal.signal(signal.SIGXFSZ,signal.SIG_IGN);resource.setrlimit(resource.RLIMIT_FSIZE,(64,64))
out=O/'write-failure';q=run(cmd(ref,src,out),limited);assert q.returncode!=0 and not out.exists();guards.append('write-failure');no_stage(O)
# Corrupted CSI, late data and disallowed Rust profile never publish.
for name in ['csi-eof','late-record','nonregion-rust']:
 d=O/name;d.mkdir();inp=d/'input.g.vcf.gz';origin=src
 if name=='late-record':origin=d/'bad.g.vcf';origin.write_bytes(src.read_bytes()+b'broken\n')
 if name=='nonregion-rust':origin=D/'mixed/rust.g.vcf'
 pysam.tabix_compress(str(origin),str(inp));index=pathlib.Path(str(inp)+'.csi');index.write_bytes((O/'mixed/CSI.g.vcf.gz.csi').read_bytes())
 if name=='csi-eof':index.write_bytes(index.read_bytes()[:-28])
 out=d/'bundle';q=run(cmd(ref,inp,out,True));assert q.returncode!=0 and not out.exists();no_stage(d);guards.append(name)
out=O/'nonregion-plain';c=cmd(ref,D/'mixed/rust.g.vcf',out);i=c.index('--rust-indexed-reference');del c[i:i+2];q=run(c);assert q.returncode!=0 and not out.exists();guards.append('nonregion-plain');no_stage(O)
# Identical target, independent stages: exactly one winner, never paired-file exposure.
out=O/'race';ps=[subprocess.Popen(list(map(str,cmd(ref,src,out))),cwd='/tmp',env={'PATH':''},stdout=subprocess.PIPE,stderr=subprocess.PIPE,text=True) for _ in range(2)]
messages=[p.communicate() for p in ps];assert sorted(p.returncode for p in ps)==[0,2],messages;verify(out,expected);no_stage(O);guards.append('same-target-race')
(O/'results.json').write_text(json.dumps({'checks':checks,'guards':guards,'race_complete_bundle':True,'queries':2*(len(checks)+1),'binary_sha256':sha(B),'runtime_PATH':'','scope':'installed native short-reference two-sample single-SNP; output CSI separate from input format'},indent=2)+'\n');print('PASS',len(checks),'complete bundles + race winner;',2*(len(checks)+1),'CSI queries;',len(guards),'guards')
