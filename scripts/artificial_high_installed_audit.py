#!/usr/bin/env python3
"""Audit installed artificial acceptance entry; never generates reference/BAM data."""
import argparse,hashlib,json,pathlib,subprocess,signal,resource
import pysam
R=pathlib.Path(__file__).resolve().parents[1];p=argparse.ArgumentParser();p.add_argument('--install',type=pathlib.Path,required=True);p.add_argument('--data',type=pathlib.Path,required=True);p.add_argument('--out',type=pathlib.Path,required=True);a=p.parse_args();I=a.install.resolve();D=a.data.resolve();O=a.out.resolve();O.mkdir(parents=True,exist_ok=False)
B=I/'bin/artificial_high_acceptance';G=I/'bin/gatkrs';gold=json.loads((D/'results.json').read_text());checks=[];guards=[]
def sha(p):
 h=hashlib.sha256()
 with p.open('rb') as f:
  for c in iter(lambda:f.read(1<<20),b''):h.update(c)
 return h.hexdigest()
assert sha(D/'ref.fa')==gold['reference']['sha256']
inputs={str(p):sha(p) for p in D.iterdir() if p.is_file() and p.suffix in ['.vcf','.fa','.fai','.dict','.json']}
def args(out,order='AB',indexer=G,left=None):return list(map(str,[B,'--artificial-contract',D/'ref.fa',left or D/(order[0]+'.g.vcf'),D/(order[1]+'.g.vcf'),indexer,out]))
def run(argv,pre=None):return subprocess.run(argv,cwd='/tmp',env={'PATH':''},capture_output=True,text=True,preexec_fn=pre)
def rows(p):return [l for l in p.read_text().splitlines() if not l.startswith('#')]
def clean():assert not list(O.glob('.gatkrs-artificial-stage-*'))
def verify(out,order):
 assert sorted(p.name for p in out.iterdir())==['ACCEPTANCE.txt','final.vcf','merged.g.vcf.gz','merged.g.vcf.gz.csi']
 with pysam.BGZFile(str(out/'merged.g.vcf.gz'),'rb') as f:merged=[l for l in f.read().decode().splitlines() if not l.startswith('#')]
 assert merged==rows(D/(order+'.original.g.vcf'))
 assert rows(out/'final.vcf')==rows(D/(order+'.original.vcf'))
 with pysam.TabixFile(str(out/'merged.g.vcf.gz'),index=str(out/'merged.g.vcf.gz.csi')) as t:
  pos=gold['reference']['position'];assert list(t.fetch('artificialHigh',pos-1,pos))==[merged[2]]
 checks.append({'order':order,'merged_rows':merged,'final_rows':rows(out/'final.vcf')});clean()
for order in ['AB','BA']:
 out=O/order;q=run(args(out,order));assert q.returncode==0,q.stderr;verify(out,order)
 before={p.name:sha(p) for p in out.iterdir()};q=run(args(out,order));assert q.returncode!=0 and before=={p.name:sha(p) for p in out.iterdir()};guards.append('existing-'+order);clean()
# Index failure happens after the merged BGZF exists privately.
out=O/'index-failed';q=run(args(out,indexer=pathlib.Path('/bin/false')));assert q.returncode!=0 and not out.exists();guards.append('index-failure');clean()
# Successful-but-broken index tool must not result in a published bundle.
fake=O/'bad-indexer';fake.write_text('#!/bin/sh\nfor last; do :; done\nprintf broken > "$last.csi"\n');fake.chmod(0o700)
out=O/'bad-index';q=run(args(out,indexer=fake));assert q.returncode!=0 and not out.exists();guards.append('bad-index');clean()
bad=O/'late.g.vcf';bad.write_text((D/'A.g.vcf').read_text()+'broken\n');out=O/'late-failed';q=run(args(out,left=bad));assert q.returncode!=0 and not out.exists();guards.append('late-input');clean()
empty=O/'existing-empty';empty.mkdir();q=run(args(empty));assert q.returncode!=0 and list(empty.iterdir())==[];guards.append('empty-target');clean()
def limited():
 signal.signal(signal.SIGXFSZ,signal.SIG_IGN);resource.setrlimit(resource.RLIMIT_FSIZE,(64,64))
out=O/'write-failed';q=run(args(out),limited);assert q.returncode!=0 and not out.exists();guards.append('write-limit');clean()
# Both processes use the exact same final destination.
out=O/'race';ps=[subprocess.Popen(args(out),cwd='/tmp',env={'PATH':''},stdout=subprocess.PIPE,stderr=subprocess.PIPE,text=True) for _ in range(2)]
results=[p.communicate() for p in ps];assert sorted(p.returncode for p in ps)==[0,2],results;verify(out,'AB');guards.append('same-target-race');clean()
assert inputs=={p:sha(pathlib.Path(p)) for p in inputs}
report={'checks':checks,'guards':guards,'runtime_PATH':'','cwd':'/tmp','inputs_unchanged':inputs,'binary_sha256':{'gatkrs':sha(G),'example':sha(B)},'scope':'installed Linux artificial contract, three full bundles including race winner; no production admission'}
(O/'results.json').write_text(json.dumps(report,indent=2)+'\n');print('PASS 3 full bundles and CSI queries; 8 guards; original artifacts unchanged')
