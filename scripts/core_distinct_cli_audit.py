#!/usr/bin/env python3
"""Installed independent single-site chain, existing frozen native evidence only."""
import argparse, pathlib, json, hashlib, subprocess, gzip, concurrent.futures, resource, signal
import pysam
R=pathlib.Path(__file__).resolve().parents[1]
p=argparse.ArgumentParser();p.add_argument('--bin',type=pathlib.Path,required=True);p.add_argument('--out',type=pathlib.Path,required=True);a=p.parse_args();B=a.bin.resolve();O=a.out.resolve();O.mkdir(parents=True,exist_ok=False)
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
rows=lambda text:[l for l in text.splitlines() if not l.startswith('#')]
checks=[];guards=[];hashes={};queries=[]
def run(c,fault=False):
 def pre():signal.signal(signal.SIGXFSZ,signal.SIG_IGN);resource.setrlimit(resource.RLIMIT_FSIZE,(32,32))
 return subprocess.run(list(map(str,c)),env={'PATH':''},cwd='/tmp',capture_output=True,text=True,timeout=30,preexec_fn=pre if fault else None)
def command(tool,ref,inputs,out,bundle=False):return [B,tool,'--rust-experimental','true','--rust-distinct-snp','true','-R',ref,*sum((['-V',v] for v in inputs),[]),'-O',out,*(['--rust-output-bundle','CSI'] if bundle else ['--create-output-variant-index','false'])]
def reject(label,c,fault=False):
 before={str(p):sha(p) for p in O.rglob('*') if p.is_file()};q=run(c,fault);assert q.returncode!=0,(label,q.stderr);assert before=={str(p):sha(p) for p in O.rglob('*') if p.is_file()};assert not list(O.rglob('.gatk-*'));guards.append(dict(case=label,error=q.stderr.strip()))
groups=[('distinct-joint','distinct-alt','distinct-joint-final',['distinct_alt','swapped_alt']),('trim-joint','trim-native-boundary','trim-joint',['q20','q21']),('lowconf-joint','lowconf-native','lowconf-joint',['q20-20','q20-21','q21-21'])]
for manifest,prepared,saved,names in groups:
 d=json.loads((R/'native-gvcf-oracle'/f'{manifest}-verification.json').read_text());native=d.get('native_manifest',d.get('native_input_hashes'))
 for name in names:
  F=R/'tests/work'/prepared/name;case=next(c for c in d['cases'] if c.get('name',c.get('case'))==name)
  for n in ['ref.fa','A.g.vcf','B.g.vcf','original.g.vcf','original.vcf']:
   assert sha(F/n)==native[name]['hashes'][n];hashes[str(F/n)]=sha(F/n)
  for order in case['orders']:
   label=manifest+'-'+name+'-'+order['order'];merged=O/(label+'.g.vcf');final=O/(label+'-bundle')
   expected_merge=order.get('merged_rows',order.get('merged'));expected=order.get('final_rows',order.get('final'))
   q=run(command('CombineGVCFs',F/'ref.fa',[F/(s+'.g.vcf') for s in order['order']],merged));assert q.returncode==0,(label,q.stderr);assert rows(merged.read_text())==expected_merge
   q=run(command('GenotypeGVCFs',F/'ref.fa',[merged],final,True));assert q.returncode==0,(label,q.stderr)
   v=final/'final.vcf.gz';text=gzip.decompress(v.read_bytes()).decode();assert rows(text)==expected
   h=next(l for l in text.splitlines() if l.startswith('#CHROM'));assert h.endswith('\tA\tB')
   with pysam.VariantFile(str(v)) as vf:
    assert list(vf.header.samples)==['A','B'];records=list(vf);assert len(records)==len(expected)
    for rec in records:
     n=len(rec.alleles);assert all(len(s['AD'])==n and len(s['PL'])==n*(n+1)//2 for s in rec.samples.values())
   with pysam.TabixFile(str(v),index=str(v)+'.csi') as t:
    if not expected:
     assert list(t.contigs)==[] and list(t.fetch())==[];queries.append(dict(case=label,empty_index=True,indexed_contigs=[]))
    for lo,hi in ([(0,1600),(450,451),(451,452)] if expected else []):
     found=list(t.fetch('chr1',lo,hi));assert found==(expected if lo<=450<hi else []);queries.append(dict(case=label,start=lo,end=hi,count=len(found)))
   for kind in ['original','rust']:
    source=R/'tests/work'/saved/name/(order['order']+'.'+kind+'.g.vcf');assert rows(source.read_text())==expected_merge;hashes[str(source)]=sha(source)
    dest=O/(label+'-'+kind+'.vcf');q=run(command('GenotypeGVCFs',F/'ref.fa',[source],dest));assert q.returncode==0,(label,kind,q.stderr);assert rows(dest.read_text())==expected
   reject('existing-'+label,command('GenotypeGVCFs',F/'ref.fa',[merged],final,True))
   checks.append(dict(case=label,merged_rows=expected_merge,final_rows=expected,sample_header=h,merged_sha256=sha(merged)))
# Validate negative records even for the naturally empty branch. No new sites/BAM/Caller.
F=R/'tests/work/lowconf-native/q20-20';source=F/'original.g.vcf';text=source.read_text()
for name in ['PL-map','AD-map','SB','MQ','GQ','duplicate-INFO','missing-INFO','late-bad','wrong-REF','wrong-producer','sample-columns','format']:
 ls=text.splitlines();i=next(i for i,l in enumerate(ls) if not l.startswith('#') and l.split('\t')[4]!='<NON_REF>');f=ls[i].split('\t');s=f[9].split(':')
 if name=='PL-map':v=s[4].split(',');v[1]=str(int(v[1])+1);s[4]=','.join(v)
 if name=='AD-map':s[1]='2,1,1,0'
 if name=='SB':s[5]='1,0,2,0'
 if name=='MQ':f[7]=f[7].replace('28800,8','28800,7')
 if name=='GQ':s[3]='99'
 if name=='duplicate-INFO':f[7]+=';DP=8'
 if name=='missing-INFO':f[7]=';'.join(x for x in f[7].split(';') if not x.startswith('RAW_MQandDP='))
 if name=='wrong-REF':f[3]='A'
 if name=='sample-columns':f.pop()
 if name=='format':f[8]='GT:AD:DP:GQ:MIN_DP:PL:SB'
 f[9]=':'.join(s);ls[i]='\t'.join(f)
 if name=='late-bad':ls.append('broken')
 if name=='wrong-producer':ls=[l.replace('##source=CombineGVCFs','##source=unknown') for l in ls]
 changed='\n'.join(ls)+'\n';assert changed!=text,name;bad=O/(name+'.g.vcf');bad.write_text(changed)
 reject('empty-'+name,command('GenotypeGVCFs',F/'ref.fa',[bad],O/(name+'.vcf')))
for tool,inputs in [('CombineGVCFs',[F/'A.g.vcf',F/'B.g.vcf']),('GenotypeGVCFs',[source])]:
 suffix='.g.vcf' if tool=='CombineGVCFs' else '.vcf';c=command(tool,F/'ref.fa',inputs,O/(tool+'-default'+suffix));i=c.index('--rust-distinct-snp');del c[i:i+2];reject(tool+'-default',c)
 for flag,value in [('--rust-single-insertion','true'),('--rust-single-deletion','true'),('--rust-cohort-size','4'),('--rust-index-format','CSI')]:reject(tool+flag,command(tool,F/'ref.fa',inputs,O/(tool+flag+suffix))+[flag,value])
 reject(tool+'-write',command(tool,F/'ref.fa',inputs,O/(tool+'-write'+suffix)),True)
# Concurrent bundle publication: one complete directory wins even for empty result.
out=O/'race';c=command('GenotypeGVCFs',F/'ref.fa',[source],out,True)
with concurrent.futures.ThreadPoolExecutor(2) as pool:rr=list(pool.map(lambda _:run(c),range(2)))
assert sorted(r.returncode==0 for r in rr)==[False,True];assert rows(gzip.decompress((out/'final.vcf.gz').read_bytes()).decode())==[];guards.append('empty-race-one-winner')
assert hashes=={p:sha(pathlib.Path(p)) for p in hashes}
(O/'results.json').write_text(json.dumps(dict(checks=checks,guards=guards,queries=queries,input_hashes=hashes,binary_sha256=sha(B),runtime_path=''),indent=2)+'\n')
print('PASS',len(checks),'chains',len(queries),'CSI queries',len(guards),'guards')
