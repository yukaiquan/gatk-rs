#!/usr/bin/env python3
"""Installed region Genotype opt-in; approved saved files only."""
import argparse,pathlib,json,hashlib,subprocess,shutil
import pysam
R=pathlib.Path(__file__).resolve().parents[1];p=argparse.ArgumentParser();p.add_argument('--bin',required=True);p.add_argument('--out',required=True);a=p.parse_args();B=pathlib.Path(a.bin).resolve();O=pathlib.Path(a.out).resolve();O.mkdir(parents=True,exist_ok=False)
F=R/'tests/work/nonref-likelihoods/balanced24/ref.fa';oracle=json.loads((R/'docs/core-region-input-results.json').read_text());sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest();assert sha(F)==oracle['input_hashes'][str(F)]
rows=lambda p:[l for l in p.read_text().splitlines() if not l.startswith('#')]
def run(cmd):return subprocess.run(list(map(str,cmd)),cwd='/tmp',env={'PATH':''},capture_output=True,text=True,timeout=45)
def command(src,out,enabled=True):return [B,'GenotypeGVCFs','--rust-experimental','true','--rust-index-format','CSI','--rust-indexed-reference','true','-R',F,'-V',src,'-O',out,'--create-output-variant-index','false']+(['--rust-check-csi-association','true'] if enabled else [])
checks=[];guards=[]
for order in ['SR','RS']:
 e=next(c for c in oracle['cases'] if c['order']==order)
 for producer,source in [('original',R/'tests/work/core-region-input-v3'/(order+'.original.g.vcf')),('native',R/'tests/work/region-chain-session-v2'/(order+'.g.vcf'))]:
  assert rows(source)==e['merged_rows']
  for l in rows(source):
   f=l.split('\t');ks=f[8].split(':')
   for sample in f[9:]:
    dp=dict(zip(ks,sample.split(':'))).get('DP','.')
    assert dp=='.' or int(dp)>0
  for indexer in ['htslib','native']:
   label=order+'-'+producer+'-'+indexer;src=O/(label+'.g.vcf.gz');pysam.tabix_compress(str(source),str(src))
   if indexer=='htslib':pysam.tabix_index(str(src),preset='vcf',csi=True)
   else:
    q=run([B,'IndexFeatureFile','-I',src,'--rust-index-format','CSI']);assert q.returncode==0,q.stderr
   out=O/(label+'.vcf');q=run(command(src,out));assert q.returncode==0,q.stderr;assert rows(out)==e['final_rows'];checks.append(dict(case=label,source_sha256=sha(source),rows=rows(out)))
   before=out.read_bytes();q=run(command(src,out));assert q.returncode!=0 and out.read_bytes()==before;guards.append(label+'-overwrite')
# Nonbiological short text makes a structurally valid index for a different contig.
p=O/'wrong.vcf';p.write_text('##fileformat=VCFv4.2\n##contig=<ID=label,length=100>\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\nlabel\t10\t.\tA\tT\t.\t.\t.\n');gz=pathlib.Path(str(p)+'.gz');pysam.tabix_compress(str(p),str(gz));pysam.tabix_index(str(gz),preset='vcf',csi=True)
for producer in ['original','native']:
 src=O/('bad-'+producer+'.g.vcf.gz');shutil.copyfile(O/('SR-'+producer+'-native.g.vcf.gz'),src);shutil.copyfile(str(gz)+'.csi',str(src)+'.csi')
 out=O/('bad-'+producer+'.vcf');q=run(command(src,out));assert q.returncode!=0 and not out.exists();assert 'CSI' in q.stderr;guards.append(dict(case='mismatched-'+producer,error=q.stderr.strip()))
 # Default structural-only acceptance remains unchanged for the same input.
 out=O/('default-'+producer+'.vcf');q=run(command(src,out,False));assert q.returncode==0,q.stderr;assert rows(out)==oracle['cases'][0]['final_rows'];checks.append(dict(case='unchanged-default-'+producer,rows=rows(out)))
base=O/'SR-native-native.g.vcf.gz'
for label,edit in [('no-indexed',lambda c:c[:c.index('--rust-indexed-reference')]+c[c.index('--rust-indexed-reference')+2:]),('duplicate',lambda c:c+['--rust-check-csi-association','true']),('bad-value',lambda c:c[:-1]+['false'])]:
 out=O/(label+'.vcf');q=run(edit(command(base,out)));assert q.returncode!=0 and not out.exists();guards.append(label)
report=dict(checks=checks,guards=guards,installed_sha256=sha(B),runtime_PATH='',scope='single frozen positive-depth region fixture, two orders, original/native producers and native/HTSlib CSI; not all external indexes')
(O/'results.json').write_text(json.dumps(report,indent=2)+'\n');print('PASS',len(checks),'complete final comparisons;',len(guards),'guards')
