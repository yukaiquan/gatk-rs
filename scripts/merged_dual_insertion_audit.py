#!/usr/bin/env python3
"""Only saved, hashed native insertion files; never generate BAM, run Caller or Java."""
import argparse,hashlib,json,pathlib,subprocess
R=pathlib.Path(__file__).resolve().parents[1];p=argparse.ArgumentParser();p.add_argument('--out',type=pathlib.Path,required=True);a=p.parse_args();O=a.out.resolve();O.mkdir(parents=True,exist_ok=False)
B=R/'target/debug/examples/merged_genotype_dev';F=R/'tests/work/simple-indel/insertion_dual';C=R/'tests/work/simple-indel-check-final/insertion_dual'
M=json.loads((R/'native-gvcf-oracle/simple-indel-verification.json').read_text());case=next(c for c in M['cases'] if c['case']=='insertion_dual')
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest();rows=lambda p:[l for l in p.read_text().splitlines() if not l.startswith('#')];hashes={};checks=[];guards=[]
# Verify original provenance against the earlier committed manifest without opening any BAM.
for name in ['ref.fa','A.g.vcf','B.g.vcf','original.g.vcf','original.vcf']:
 f=F/name;assert sha(f)==case['hashes'][name];hashes[str(f)]=sha(f)
assert rows(F/'original.g.vcf')==case['results'][0]['original_intermediate']
def run(mode,source,out,ref=F/'ref.fa'):
 return subprocess.run([str(B),mode,str(ref),str(source),str(out)],cwd='/tmp',env={'PATH':''},capture_output=True,text=True,timeout=30)
for order in case['results']:
 for mode,name in [('dual-insertion-original','original.g.vcf'),('dual-insertion-rust','merged.vcf')]:
  source=C/(order['order']+'.'+name);expected=C/(order['order']+'.original.vcf');assert rows(source)==order['original_intermediate'];assert rows(expected)==order['original_final'];hashes[str(source)]=sha(source);hashes[str(expected)]=sha(expected)
  out=O/(order['order']+'-'+mode+'.vcf');q=run(mode,source,out);assert q.returncode==0,q.stderr;assert rows(out)==rows(expected)
  before=out.read_bytes();q=run(mode,source,out);assert q.returncode!=0 and before==out.read_bytes();guards.append('existing-'+out.name)
  checks.append(dict(order=order['order'],source=mode,input_sha256=sha(source),complete_final_rows=rows(out),intermediate_records=len(rows(source))))
source=F/'original.g.vcf';text=source.read_text();q=run('dual-insertion-original',source,O/'original-hashed.vcf');assert q.returncode==0 and rows(O/'original-hashed.vcf')==rows(F/'original.vcf');checks.append(dict(source='hash-locked-original',complete_final_rows=rows(O/'original-hashed.vcf')))
def reject(label,content=None,mode='dual-insertion-original',src=None,ref=F/'ref.fa'):
 if content is not None:src=O/(label+'.g.vcf');src.write_text(content)
 out=O/(label+'.vcf');before={str(p):sha(p) for p in O.iterdir() if p.is_file()};q=run(mode,src or source,out,ref);assert q.returncode==2,(label,q.stderr);assert before=={str(p):sha(p) for p in O.iterdir() if p.is_file()};assert not list(O.glob('.gatk*'));guards.append(dict(case=label,error=q.stderr.strip()))
reject('old-single-insertion-mode',mode='insertion-original');reject('old-SNP-mode',mode='original');reject('wrong-producer',mode='dual-insertion-rust')
for label in ['snp','long-insertion','repeat-anchor','deletion','missing-NON_REF','AD','PL','SB','MQ','unknown-INFO','late-bad','truncated','REF','missing-second-AD','second-SB','second-PL','added-MIN_DP']:
 ls=text.splitlines();site=next(i for i,l in enumerate(ls) if not l.startswith('#') and l.split('\t')[4]!='<NON_REF>');f=ls[site].split('\t');v=f[9].split(':')
 if label=='snp':f[4]='C,<NON_REF>'
 if label=='long-insertion':f[4]='TCG,<NON_REF>'
 if label=='repeat-anchor':f[4]='TT,<NON_REF>'
 if label=='deletion':f[3]='TC';f[4]='T,<NON_REF>'
 if label=='missing-NON_REF':f[4]='TC'
 if label=='AD':v[1]='12,12'
 if label=='PL':v[4]='377,0,377'
 if label=='SB':v[5]='0,0,0,0'
 if label=='MQ':f[7]=f[7].replace('RAW_MQandDP=76800,48','RAW_MQandDP=76800,47')
 if label=='unknown-INFO':f[7]+=';Unknown=1'
 if label=='REF':f[3]='A'
 if label=='missing-second-AD':f[10]=f[10].replace('12,12,0','.',1)
 if label=='second-SB':f[10]=f[10].rsplit(':',1)[0]+':12,0,11,0'
 if label=='second-PL':
  b=f[10].split(':');b[4]='0,377,377,413,414,826';f[10]=':'.join(b)
 if label=='added-MIN_DP':
  f[8]='GT:AD:DP:GQ:MIN_DP:PL:SB';v.insert(4,'24');b=f[10].split(':');b.insert(4,'24');f[10]=':'.join(b)
 f[9]=':'.join(v);ls[site]='\t'.join(f)
 if label=='late-bad':ls.append('broken')
 if label=='truncated':ls[-1]=ls[-1].rsplit(':',1)[0]
 changed='\n'.join(ls)+'\n';assert changed!=text,label;reject(label,changed)
# No second-site, zero-depth or flat-tail mutation is used.
q=run('original',R/'tests/work/core-tail-final/covered_reference/order01/original.g.vcf',O/'old-snp.vcf',R/'tests/work/core-acceptance-native/ref.fa');assert q.returncode==0,q.stderr
expected=R/'tests/work/core-tail-final/covered_reference/order01/original.vcf';assert rows(O/'old-snp.vcf')==rows(expected);guards.append('old-positive-SNP')
public=O/'public-refused.vcf'
q=subprocess.run([str(R/'target/debug/gatkrs'),'GenotypeGVCFs','--rust-experimental','true','-R',str(F/'ref.fa'),'-V',str(source),'-O',str(public),'--create-output-variant-index','false'],cwd='/tmp',env={'PATH':''},capture_output=True,text=True,timeout=30)
assert q.returncode!=0 and not public.exists();guards.append(dict(case='public-CLI-still-refuses-insertion',error=q.stderr.strip()))
public2=O/'public-single-mode-refused.vcf'
q=subprocess.run([str(R/'tests/work/core-deletion-install/bin/gatkrs'),'GenotypeGVCFs','--rust-experimental','true','--rust-single-insertion','true','-R',str(F/'ref.fa'),'-V',str(source),'-O',str(public2),'--create-output-variant-index','false'],cwd='/tmp',env={'PATH':''},capture_output=True,text=True,timeout=30)
assert q.returncode!=0 and not public2.exists();guards.append('installed-single-contributor-mode-still-refuses-dual')
assert hashes=={p:sha(pathlib.Path(p)) for p in hashes}
(O/'results.json').write_text(json.dumps(dict(checks=checks,guards=guards,source_hashes=hashes,previous_manifest='native-gvcf-oracle/simple-indel-verification.json',runtime_path='',scope='internal independently reopened dual-contributor insertion; public CLI unchanged'),indent=2)+'\n');print('PASS',len(checks),'full-row comparisons',len(guards),'guards')
