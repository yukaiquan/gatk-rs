#!/usr/bin/env python3
"""Actual-command negative boundaries and old uniform quality behavior."""
import argparse,pathlib,subprocess,json,hashlib
import pysam
R=pathlib.Path(__file__).resolve().parents[1];p=argparse.ArgumentParser();p.add_argument('--prepared',type=pathlib.Path,required=True);p.add_argument('--uniform30',type=pathlib.Path,required=True);p.add_argument('--mixed',type=pathlib.Path,required=True);p.add_argument('--out',type=pathlib.Path,required=True);a=p.parse_args();O=a.out.resolve();O.mkdir(parents=True,exist_ok=False);EX=R/'target/debug/examples/rust_joint_dev';IV='chr1:301-750';guards=[];checks=[]
def run(args):return subprocess.run(list(map(str,args)),env={'PATH':''},capture_output=True,text=True,timeout=180)
def rows(p):return [x for x in p.read_text().splitlines() if not x.startswith('#')]
def snap():return {str(p):hashlib.sha256(p.read_bytes()).hexdigest() for p in O.rglob('*') if p.is_file()}
def reject(name,args):
 before=snap();r=run(args);assert r.returncode==2 and not r.stdout and snap()==before,(name,r.returncode,r.stderr);guards.append({'case':name,'error':r.stderr.strip()})
for quality in [30,40]:
 for c in [1,2]:
  ref=a.prepared.resolve()/f'n5_c{c}/ref.fa';d=a.uniform30.resolve()/f'c{c}' if quality==30 else a.prepared.resolve()/f'n5_c{c}';out=O/f'q{quality}-c{c}.vcf';r=run([EX,'bam',ref,out,IV,'--contributors',c,*[d/(n+'.bam') for n in ['Z','M','H','D','A']]]);assert r.returncode==0,r.stderr;expected=d/('forward.original.joint.vcf' if quality==30 else '01234.original.joint.vcf');assert rows(out)==rows(expected);checks.append({'quality':quality,'contributors':c,'rows':rows(out)})
d=a.mixed.resolve()/'alt-low';ref=a.prepared.resolve()/'n3_c2/ref.fa';bams=[d/(n+'.bam') for n in ['Z','M','H']]
for role,index in [('snp',0),('reference',2)]:
 for q in [0,9,17,18,19,41,255]:
  bad=O/f'{role}-q{q}.bam'
  with pysam.AlignmentFile(str(bams[index]),'rb') as src,pysam.AlignmentFile(str(bad),'wb',header=src.header) as dst:
   reads=list(src)
   for i,r in enumerate(reads):
    if i==len(reads)-1:
     qs=list(r.query_qualities);qs[-1]=q;r.query_qualities=qs
    dst.write(r)
  for existing in [False,True]:
   dest=O/f'{role}-q{q}-{existing}.vcf'
   if existing:dest.write_text('preserve\n')
   inputs=list(bams);inputs[index]=bad;reject(f'{role}-q{q}-{existing}',[EX,'bam',ref,dest,IV,'--contributors',2,*inputs])
for case in ['within','between','alt-low','alt-high']:
 d=a.mixed.resolve()/case;inputs=[d/(n+'.bam') for n in ['Z','M','H']];dest=O/(case+'.vcf');dest.write_text('preserve\n');reject(case+'-existing',[EX,'bam',ref,dest,IV,'--contributors',2,*inputs])
 bad=O/(case+'-truncated.bam');bad.write_bytes(inputs[-1].read_bytes()[:80])
 for existing in [False,True]:
  out=O/f'{case}-truncated-{existing}.vcf'
  if existing:out.write_text('preserve\n')
  reject(case+f'-truncated-{existing}',[EX,'bam',ref,out,IV,'--contributors',2,*inputs[:-1],bad])
 for suffix in ['.idx','.tbi','.csi']:
  out=O/(case+suffix+'.vcf');pathlib.Path(str(out)+suffix).write_text('preserve\n');reject(case+suffix,[EX,'bam',ref,out,IV,'--contributors',2,*inputs])
d=a.mixed.resolve()/'alt-low';sources=[d/(n+'.rust.g.vcf') for n in ['Z','M','H']]
for value in ['13','-13','NaN','inf']:
 bad=O/(value+'.g.vcf');lines=sources[0].read_text().splitlines();import re
 lines=[re.sub(r'BaseQRankSum=[^;]+','BaseQRankSum='+value,l) if not l.startswith('#') and 'BaseQRankSum=' in l else l for l in lines];bad.write_text('\n'.join(lines)+'\n');reject('invalid-rank-'+value,[EX,'joint',ref,O/(value+'.vcf'),bad,*sources[1:]])
(O/'results.json').write_text(json.dumps({'uniform_regression':checks,'guards':guards},indent=2)+'\n');print(len(checks),'uniform comparisons;',len(guards),'guards passed')
