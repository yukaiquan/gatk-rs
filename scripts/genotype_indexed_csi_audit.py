#!/usr/bin/env python3
"""Installed indexed-reference + CSI combination, frozen native annotations only."""
import argparse,gzip,hashlib,json,pathlib,shutil,subprocess
import pysam
R=pathlib.Path(__file__).resolve().parents[1];p=argparse.ArgumentParser();p.add_argument('--bin',required=True,type=pathlib.Path);p.add_argument('--out',required=True,type=pathlib.Path);a=p.parse_args();B=a.bin.resolve();O=a.out.resolve();O.mkdir(parents=True,exist_ok=False)
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest();rows=lambda t:[x for x in t.splitlines() if not x.startswith('#')];checks=[];guards=[]
def run(c):return subprocess.run(list(map(str,c)),cwd='/tmp',env={'PATH':''},capture_output=True,text=True)
def cmd(ref,src,out,csi=True):return [B,'GenotypeGVCFs','--rust-experimental','true','--rust-indexed-reference','true','-R',ref,'-V',src,'-O',out,'--create-output-variant-index','false']+(['--rust-index-format','CSI'] if csi else [])
def pack(src,z):
 pysam.tabix_compress(str(src),str(z));assert gzip.decompress(z.read_bytes())==src.read_bytes()
 q=run([B,'IndexFeatureFile','--rust-index-format','CSI','-I',z]);assert q.returncode==0,q.stderr
 return z
jobs=[];D=R/'tests/work/native-strands';manifest=json.loads((D/'verification.json').read_text())
for c in manifest['cases']:
 d=D/c['case']
 for f in ['ref.fa','A.g.vcf','B.g.vcf','original.g.vcf','original.vcf']:assert sha(d/f)==c['input_hashes'][f]
 jobs.append((c['case'],d/'ref.fa',d/'original.g.vcf',rows((d/'original.vcf').read_text()),'original'))
region=json.loads((R/'docs/core-region-input-results.json').read_text());ref=R/'tests/work/nonref-likelihoods/balanced24/ref.fa'
assert sha(ref)==region['input_hashes'][str(ref)]
for c in region['cases']:
 for mode,src in [('original',R/'tests/work/core-region-input-v3'/(c['order']+'.original.g.vcf')),('rust-region',R/'tests/work/combine-region-v3'/(c['order']+'.g.vcf'))]:
  assert rows(src.read_text())==c['merged_rows'];jobs.append((mode+'-'+c['order'],ref,src,c['final_rows'],mode))
for name,ref,src,expected,producer in jobs:
 d=O/name;d.mkdir();z=pack(src,d/'input.g.vcf.gz')
 for suffix in ['.vcf','.vcf.gz']:
  out=d/('final'+suffix);q=run(cmd(ref,z,out));assert q.returncode==0,(name,q.stderr)
  text=gzip.decompress(out.read_bytes()).decode() if suffix.endswith('.gz') else out.read_text();assert rows(text)==expected
  checks.append({'case':name,'producer':producer,'input_sha256':sha(src),'output':suffix,'complete_final_rows':expected})
  before=out.read_bytes();q=run(cmd(ref,z,out));assert q.returncode!=0 and before==out.read_bytes();guards.append(name+suffix+'-overwrite')
 # Existing plain path remains identical, without CSI option.
 out=d/'plain.vcf';q=run(cmd(ref,src,out,False));assert q.returncode==0,q.stderr;assert rows(out.read_text())==expected
 with pysam.TabixFile(str(z),index=str(z)+'.csi') as t:
  pos=int(expected[0].split('\t')[1]);contig=expected[0].split('\t')[0]
  expected_site=[l for l in rows(src.read_text()) if int(l.split('\t')[1])==pos];assert list(t.fetch(contig,pos-1,pos))==expected_site
base=O/'mixed/input.g.vcf.gz';data=base.read_bytes();idx=pathlib.Path(str(base)+'.csi').read_bytes();ref=D/'mixed/ref.fa'
for name in ['missing-payload','empty-payload','data-eof','data-crc','truncated-data','missing-csi','csi-eof','csi-crc','csi-magic','csi-gzip','tbi-conflict','idx-conflict','late-record','nonregion-rust']:
 d=O/name;d.mkdir();z=d/'input.g.vcf.gz';index=pathlib.Path(str(z)+'.csi');z.write_bytes(data);index.write_bytes(idx)
 if name=='missing-payload':z.unlink()
 elif name=='empty-payload':z.write_bytes(data[-28:])
 elif name=='data-eof':z.write_bytes(data[:-28])
 elif name=='data-crc':
  v=bytearray(data);size=int.from_bytes(v[16:18],'little')+1;v[size-8]^=1;z.write_bytes(v)
 elif name=='truncated-data':z.write_bytes(data[:len(data)//2])
 elif name=='missing-csi':index.unlink()
 elif name=='csi-eof':index.write_bytes(idx[:-28])
 elif name=='csi-crc':
  v=bytearray(idx);size=int.from_bytes(v[16:18],'little')+1;v[size-8]^=1;index.write_bytes(v)
 elif name=='csi-magic':index.write_bytes(b'bad')
 elif name=='csi-gzip':index.write_bytes(gzip.compress(gzip.decompress(idx)))
 elif name=='tbi-conflict':pathlib.Path(str(z)+'.tbi').write_bytes(b'conflict')
 elif name=='idx-conflict':pathlib.Path(str(z)+'.idx').write_bytes(b'conflict')
 elif name=='late-record':
  raw=d/'late.g.vcf';raw.write_bytes(gzip.decompress(data)+b'broken\n');z.unlink();pysam.tabix_compress(str(raw),str(z))
 elif name=='nonregion-rust':z.unlink();pysam.tabix_compress(str(D/'mixed/rust.g.vcf'),str(z))
 out=d/'final.vcf.gz';before={p.name:sha(p) for p in d.iterdir()};q=run(cmd(ref,z,out));assert q.returncode!=0 and not out.exists(),(name,q.stderr);assert before=={p.name:sha(p) for p in d.iterdir()};guards.append({'case':name,'error':q.stderr.strip()})
for name in ['bad-m5','bad-fai','ref-mismatch','output-sidecar']:
 d=O/name;d.mkdir();f=d/'ref.fa'
 for x in ['ref.fa','ref.fa.fai','ref.dict']:shutil.copyfile(D/'mixed'/x,d/x)
 z=d/'input.g.vcf.gz';z.write_bytes(data);pathlib.Path(str(z)+'.csi').write_bytes(idx)
 if name=='bad-m5':
  import re
  p=d/'ref.dict';p.write_text(re.sub(r'M5:[a-f0-9]{32}','M5:'+'0'*32,p.read_text()))
 elif name=='bad-fai':
  p=d/'ref.fa.fai';v=p.read_text().strip().split('\t');v[2]=str(int(v[2])+1);p.write_text('\t'.join(v)+'\n')
 elif name=='ref-mismatch':
  text=gzip.decompress(data).decode().splitlines();i=next(i for i,l in enumerate(text) if not l.startswith('#') and ',<NON_REF>' in l);v=text[i].split('\t');v[3]='C' if v[3]!='C' else 'A';text[i]='\t'.join(v);raw=d/'wrong.g.vcf';raw.write_text('\n'.join(text)+'\n');z.unlink();pysam.tabix_compress(str(raw),str(z))
 out=d/'final.vcf.gz'
 if name=='output-sidecar':pathlib.Path(str(out)+'.csi').write_bytes(b'keep')
 before={p.name:sha(p) for p in d.iterdir()};q=run(cmd(f,z,out));assert q.returncode!=0 and not out.exists(),(name,q.stderr);assert before=={p.name:sha(p) for p in d.iterdir()};guards.append({'case':name,'error':q.stderr.strip()})
report={'checks':checks,'guards':guards,'plain_regressions':len(jobs),'explicit_csi_queries':len(jobs),'runtime_PATH':'','cwd':'/tmp','binary_sha256':sha(B),'scope':'installed native short-reference two-sample single-SNP only; structural CSI, full data scan'}
(O/'results.json').write_text(json.dumps(report,indent=2)+'\n');print('PASS',len(checks),'whole rows;',len(jobs),'plain regressions/CSI queries;',len(guards),'guards')
