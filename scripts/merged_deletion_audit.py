#!/usr/bin/env python3
"""Reopen retained single-deletion merged artifacts; never run BAM/Caller/original tools."""
import argparse,hashlib,json,pathlib,subprocess
R=pathlib.Path(__file__).resolve().parents[1];p=argparse.ArgumentParser();p.add_argument('--out',type=pathlib.Path,required=True);a=p.parse_args();O=a.out.resolve();O.mkdir(parents=True,exist_ok=False)
B=R/'target/debug/examples/merged_genotype_dev';F=R/'tests/work/simple-indel/deletion_single';C=R/'tests/work/simple-deletion-final/deletion_single';M=json.loads((R/'native-gvcf-oracle/simple-deletion-verification.json').read_text());case=next(c for c in M['cases'] if c['case']=='deletion_single');sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest();rows=lambda t:[l for l in t.splitlines() if not l.startswith('#')];hashes={};checks=[];guards=[]
for n in ['ref.fa','A.g.vcf','B.g.vcf','original.g.vcf','original.vcf']:
 assert sha(F/n)==case['hashes'][n];hashes[str(F/n)]=sha(F/n)
def run(mode,src,out,ref=F/'ref.fa'):
 return subprocess.run([str(B),mode,str(ref),str(src),str(out)],cwd='/tmp',env={'PATH':''},capture_output=True,text=True,timeout=30)
for order in case['results']:
 for mode,suffix in [('deletion-original','original.g.vcf'),('deletion-rust','merged.vcf')]:
  source=C/(order['order']+'.'+suffix);assert rows(source.read_text())==order['intermediate_rows'];hashes[str(source)]=sha(source)
  out=O/(order['order']+'-'+mode+'.vcf');q=run(mode,source,out);assert q.returncode==0,q.stderr;assert rows(out.read_text())==order['final_rows'];assert len(rows(out.read_text()))==1
  before=sha(out);q=run(mode,source,out);assert q.returncode!=0 and sha(out)==before;guards.append('existing-'+out.name)
  checks.append(dict(order=order['order'],source=mode,input_sha256=sha(source),intermediate_records=len(order['intermediate_rows']),final_rows=rows(out.read_text())))
source=F/'original.g.vcf';text=source.read_text();out=O/'hash-locked.vcf';q=run('deletion-original',source,out);assert q.returncode==0 and rows(out.read_text())==rows((F/'original.vcf').read_text());checks.append(dict(source='hash-locked-original',final_rows=rows(out.read_text())))
def reject(label,data=None,mode='deletion-original'):
 src=source
 if data is not None:src=O/(label+'.g.vcf');src.write_text(data)
 before={str(p):sha(p) for p in O.iterdir() if p.is_file()};q=run(mode,src,O/(label+'.vcf'));assert q.returncode==2,(label,q.stderr);assert before=={str(p):sha(p) for p in O.iterdir() if p.is_file()};assert not list(O.glob('.gatk*'));guards.append(dict(case=label,error=q.stderr.strip()))
reject('old-SNP-mode',mode='original');reject('insertion-mode',mode='insertion-original');reject('wrong-producer',mode='deletion-rust')
for label in ['second-REF-base','long-REF','missing-star','star-REF','star-position','star-AD','star-PL','star-SB','star-DP','star-INFO','following-gap','anchor-PL','anchor-SB','late-malformed','truncated']:
 ls=text.splitlines();anchor=next(i for i,l in enumerate(ls) if not l.startswith('#') and l.split('\t')[4]=='T,<NON_REF>');star=anchor+1;f=ls[anchor].split('\t');t=ls[star].split('\t');assert t[4]=='*,<NON_REF>'
 if label=='second-REF-base':f[3]='TA'
 if label=='long-REF':f[3]='TCA'
 if label=='star-REF':t[3]='A'
 if label=='star-position':t[1]=str(int(t[1])+1)
 if label=='star-DP':t[7]='DP=47'
 if label=='star-INFO':t[7]+=';Unknown=1'
 if label in ['star-AD','star-PL','star-SB']:
  v=t[9].split(':');v[{'star-AD':1,'star-PL':5,'star-SB':6}[label]]={'star-AD':'11,13,0','star-PL':'415,0,413,450,449,899','star-SB':'11,1,12,0'}[label];t[9]=':'.join(v)
 if label in ['anchor-PL','anchor-SB']:
  v=f[9].split(':');v[5 if label=='anchor-PL' else 6]='414,0,413' if label=='anchor-PL' else '0,0,0,0';f[9]=':'.join(v)
 ls[anchor]='\t'.join(f);ls[star]='\t'.join(t)
 if label=='following-gap':v=ls[star+1].split('\t');v[1]=str(int(v[1])+1);ls[star+1]='\t'.join(v)
 if label=='missing-star':del ls[star]
 if label=='late-malformed':ls.append('broken')
 if label=='truncated':ls[-1]=ls[-1].rsplit(':',1)[0]
 changed='\n'.join(ls)+'\n';assert changed!=text;reject(label,changed)
# Existing insertion still uses its own shape/prior; no new fixture generation.
I=R/'tests/work/simple-indel/insertion_single';out=O/'old-insertion.vcf';q=run('insertion-original',I/'original.g.vcf',out,I/'ref.fa');assert q.returncode==0 and rows(out.read_text())==rows((I/'original.vcf').read_text());guards.append('old-insertion-unchanged')
for opt in [[],['--rust-single-insertion','true']]:
 out=O/('public-'+str(len(opt))+'.vcf');q=subprocess.run(list(map(str,[R/'target/debug/gatkrs','GenotypeGVCFs','--rust-experimental','true',*opt,'-R',F/'ref.fa','-V',source,'-O',out,'--create-output-variant-index','false'])),cwd='/tmp',env={'PATH':''},capture_output=True,text=True,timeout=30);assert q.returncode!=0 and not out.exists();guards.append('public-refusal-'+str(len(opt)))
assert hashes=={p:sha(pathlib.Path(p)) for p in hashes}
(O/'results.json').write_text(json.dumps(dict(checks=checks,guards=guards,input_hashes=hashes,previous_manifest='native-gvcf-oracle/simple-deletion-verification.json',runtime_path='',scope='one frozen deletion fixture, independent reopen, two orders/two schemas; no public admission'),indent=2)+'\n');print('PASS',len(checks),'full-row comparisons',len(guards),'guards')
