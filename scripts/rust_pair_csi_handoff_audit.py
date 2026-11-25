#!/usr/bin/env python3
"""Saved producer text bundles -> installed Combine -> independent Genotype; no Caller/BAM."""
import argparse,pathlib,json,hashlib,subprocess,gzip,sys,shutil
import pysam
R=pathlib.Path(__file__).resolve().parents[1];p=argparse.ArgumentParser();p.add_argument('--bin',type=pathlib.Path,required=True);p.add_argument('--out',type=pathlib.Path,required=True);a=p.parse_args();B=a.bin.resolve();O=a.out.resolve();O.mkdir(parents=True,exist_ok=False)
P=O/'producers';q=subprocess.run([sys.executable,str(R/'scripts/producer_output_audit.py'),'--out',str(P)],capture_output=True,text=True);assert q.returncode==0,q.stdout+q.stderr
M=json.loads((R/'docs/original-rust-pair-baseline.json').read_text());ref=R/'tests/work/nonref-likelihoods/balanced24/ref.fa';sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest();assert sha(ref)==M['input_sha256'][str(ref)]
rows=lambda s:[l for l in s.splitlines() if not l.startswith('#')];checks=[];guards=[];commands=[];queries=[]
def run(c):
 q=subprocess.run(list(map(str,c)),env={'PATH':''},cwd='/tmp',capture_output=True,text=True,timeout=30);commands.append(dict(argv=list(map(str,c)),exit=q.returncode));return q
def merge(inputs,out,csi=True):return [B,'CombineGVCFs','--rust-experimental','true','--rust-input-mode','rust-pair',*(['--rust-index-format','CSI'] if csi else []),'-R',ref,*sum((['-V',v] for v in inputs),[]),'-O',out,'--create-output-variant-index','false']
def genotype(source,out,csi=True):return [B,'GenotypeGVCFs','--rust-experimental','true','--rust-input-mode','rust-pair',*(['--rust-index-format','CSI'] if csi else []),'-R',ref,'-V',source,'-O',out,'--create-output-variant-index','false']
def ok(c):
 q=run(c);assert q.returncode==0,q.stderr

def index(v):ok([B,'IndexFeatureFile','-I',v,'--rust-index-format','CSI'])
def snapshot():return {str(p):sha(p) for p in O.rglob('*') if p.is_file()}
def reject(label,c):
 before=snapshot();q=run(c);assert q.returncode!=0,label;assert snapshot()==before;assert not list(O.rglob('.gatk-*'));guards.append(dict(case=label,error=q.stderr.strip()))
def query(v,expected,label):
 with pysam.TabixFile(str(v),index=str(v)+'.csi') as t:
  for lo,hi in [(300,750),(450,451),(740,750),(800,810)]:
   want=[]
   for row in expected:
    f=row.split('\t');info=dict(z.split('=',1) for z in f[7].split(';'));end=int(info.get('END',f[1]));
    if int(f[1])-1<hi and end>lo:want.append(row)
   found=list(t.fetch('chr1',lo,hi));assert found==want;queries.append(dict(case=label,start=lo,end=hi,count=len(found)))
for case in M['cases']:
 label=case['case']+case['order'];d=O/label;d.mkdir();inputs={s:P/(label+'-'+s)/'sample.g.vcf.gz' for s in ['snp','reference']};pair=[inputs['snp'],inputs['reference']] if case['order']=='SR' else [inputs['reference'],inputs['snp']]
 merged=d/'merged.g.vcf.gz';ok(merge(pair,merged));actual=rows(gzip.decompress(merged.read_bytes()).decode());assert actual==case['merged_rows'];index(merged);query(merged,actual,label+'-merged')
 final=d/'final.vcf.gz';ok(genotype(merged,final));actual=rows(gzip.decompress(final.read_bytes()).decode());assert actual==case['final_rows'];index(final);query(final,actual,label+'-final')
 reject(label+'-existing-merge',merge(pair,merged));reject(label+'-existing-final',genotype(merged,final));
 # Same saved producer texts retain the unchanged plain default path.
 cold=json.loads((R/'docs/three-stage-cold-results.json').read_text());old=pathlib.Path(cold['working_directory'])/label
 plainpair=[old/'snp.g.vcf',old/'reference.g.vcf'] if case['order']=='SR' else [old/'reference.g.vcf',old/'snp.g.vcf'];pm=d/'plain.g.vcf';pf=d/'plain.vcf';ok(merge(plainpair,pm,False));ok(genotype(pm,pf,False));assert rows(pm.read_text())==case['merged_rows'] and rows(pf.read_text())==case['final_rows']
 checks.append(dict(case=label,input_sha256={str(p):sha(p) for p in pair},merged_rows=case['merged_rows'],final_rows=actual,plain_equal=True))
# Transport and source failures for both independent readers, using saved text only.
snp=P/'depth1q20SR-snp/sample.g.vcf.gz';refsrc=P/'depth1q20SR-reference/sample.g.vcf.gz';merged=O/'depth1q20SR/merged.g.vcf.gz'
for tool,source in [('CombineGVCFs',snp),('GenotypeGVCFs',merged)]:
 for kind in ['missing-CSI','invalid-CSI','CSI-EOF','conflicting-TBI','data-EOF','CRC','provenance','default-TBI']:
  d=O/(tool+'-'+kind);d.mkdir();v=d/'input.g.vcf.gz';v.write_bytes(source.read_bytes());side=pathlib.Path(str(v)+'.csi');side.write_bytes(pathlib.Path(str(source)+'.csi').read_bytes())
  if kind=='missing-CSI':side.unlink()
  if kind=='invalid-CSI':side.write_bytes(b'bad')
  if kind=='CSI-EOF':side.write_bytes(side.read_bytes()[:-28])
  if kind=='conflicting-TBI':pathlib.Path(str(v)+'.tbi').write_bytes(b'bad')
  if kind=='data-EOF':v.write_bytes(v.read_bytes()[:-28])
  if kind=='CRC':
   b=bytearray(v.read_bytes());size=int.from_bytes(b[16:18],'little')+1;b[size-8]^=1;v.write_bytes(b)
  if kind=='provenance':
   text=gzip.decompress(v.read_bytes()).decode();lines=text.splitlines();lines=[('##source=unknown' if l.startswith('##source=') else l) for l in lines]
   with pysam.BGZFile(str(v),'wb') as f:f.write(('\n'.join(lines)+'\n').encode())
  out=d/('out.g.vcf' if tool=='CombineGVCFs' else 'out.vcf');c=merge([v,refsrc],out,kind!='default-TBI') if tool=='CombineGVCFs' else genotype(v,out,kind!='default-TBI');reject(tool+'-'+kind,c)
(O/'results.json').write_text(json.dumps(dict(checks=checks,queries=queries,guards=guards,commands=commands,producer_publication=json.loads((P/'results.json').read_text()),binary_sha256=sha(B),reference_sha256=sha(ref),scope='saved text producer -> real BGZF CSI -> installed rust-pair Combine and independent Genotype; no Caller/BAM',runtime_path=''),indent=2)+'\n');print('PASS',len(checks),'compressed+plain chains',len(queries),'CSI queries',len(guards),'guards')
