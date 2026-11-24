#!/usr/bin/env python3
"""Closed whole-producer regression and failures; no new joint-output implementation."""
import argparse,pathlib,subprocess,json,hashlib
import pysam
R=pathlib.Path(__file__).resolve().parents[1];p=argparse.ArgumentParser();p.add_argument('--prepared',required=True,type=pathlib.Path);p.add_argument('--single',required=True,type=pathlib.Path);p.add_argument('--out',required=True,type=pathlib.Path);a=p.parse_args();O=a.out.resolve();O.mkdir(parents=True,exist_ok=False);F=a.prepared.resolve();S=a.single.resolve()
PROBE=R/'target/debug/examples/isolated_snp_annotations_probe';SNP=R/'target/debug/examples/isolated_snp_gvcf_dev';EX=R/'target/debug/examples/rust_joint_dev'
def run(cmd):return subprocess.run(list(map(str,cmd)),capture_output=True,text=True,env={'PATH':''},timeout=120)
def rows(text):return [l for l in text.splitlines() if not l.startswith('#')]
def snap():return {str(p):hashlib.sha256(p.read_bytes()).hexdigest() for p in O.rglob('*') if p.is_file()}
guards=[]
def reject(name,cmd):
 before=snap();r=run(cmd);assert r.returncode==2 and not r.stdout and snap()==before,(name,r.returncode,r.stderr);guards.append({'case':name,'error':r.stderr.strip()})
meta=json.loads((F/'results.json').read_text());cases=[]
for f in meta['families']:
 d=F/('n'+str(f['count']))
 for c in f['samples']:
  bam=d/(c['sample']+'.bam');assert hashlib.sha256(bam.read_bytes()).hexdigest()==c['bam_sha256']
  if c['sites']:
   r=run([PROBE,'separated',bam,d/'ref.fa',meta['interval']]);assert r.returncode==0 and rows(r.stdout)==c['original_rows'],r.stderr
   reject(str(f['count'])+c['sample']+'old-single',[SNP,bam,d/'ref.fa',meta['interval'],O/(str(f['count'])+c['sample']+'.g.vcf')])
  else:
   out=O/(str(f['count'])+c['sample']+'.g.vcf');r=run([EX,'reference',d/'ref.fa',bam,meta['interval'],out]);assert r.returncode==0 and rows(out.read_text())==c['original_rows'],r.stderr
  cases.append({'count':f['count'],'sample':c['sample'],'whole_rows_exact':True})
single=[]
for d in sorted(S.iterdir()):
 if not (d/'rust.g.vcf').exists():continue
 if d.name.startswith('edge_'):
  sample=d.name[-1];bam=R/'tests/work/caller-joint-edge'/(sample+'.bam');ref=bam.parent/'ref.fa'
 elif (d/'reads.bam').exists():bam=d/'reads.bam';ref=d/'ref.fa'
 else:bam=R/'tests/work/nonref-likelihoods'/d.name/'reads.bam';ref=bam.parent/'ref.fa'
 out=O/(d.name+'.g.vcf');r=run([SNP,bam,ref,'chr1:301-750',out]);assert r.returncode==0 and out.read_bytes()==(d/'rust.g.vcf').read_bytes(),(d.name,r.stderr);single.append(d.name)
d=F/'n3';bam=d/'Z.bam';ref=d/'ref.fa'
for name in ['bad_quality','second_alt','truncated']:
 bad=O/(name+'.bam')
 if name=='truncated':bad.write_bytes(bam.read_bytes()[:100])
 else:
  with pysam.AlignmentFile(str(bam),'rb') as src,pysam.AlignmentFile(str(bad),'wb',header=src.header) as dest:
   recs=list(src)
   for i,r in enumerate(recs):
    if i==len(recs)-1:
     q=r.query_qualities
     if name=='bad_quality':q[-1]=39;r.query_qualities=q
     else:
      seq=list(r.query_sequence);seq[20]='A' if seq[20]!='A' else 'C';r.query_sequence=''.join(seq);r.query_qualities=q
    dest.write(r)
 reject(name,[PROBE,'separated',bad,ref,meta['interval']])
for iv in ['chr1:0-1250','chr1:301-1100','chr1:301-2000','chr1:301-750,chr1:801-1250']:reject(iv,[PROBE,'separated',bam,ref,iv])
# Existing joint mode must not accept the new truthful producer header.
reject('closed-joint-schema',[EX,'joint',ref,O/'final.vcf',d/'Z.rust.g.vcf',d/'M.rust.g.vcf',d/'H.rust.g.vcf'])
(O/'results.json').write_text(json.dumps({'whole':cases,'single_byte_identical':single,'guards':guards,'joint_entry_open':False},indent=2)+'\n');print('PASS',len(cases),'whole',len(single),'single',len(guards),'guards; joint closed')
