#!/usr/bin/env python3
"""Frozen Q40 pipeline and actual-BAM quality refusal checks; empty runtime PATH."""
import argparse, pathlib, subprocess, json, hashlib
import pysam
R=pathlib.Path(__file__).resolve().parents[1]
p=argparse.ArgumentParser();p.add_argument('--prepared',type=pathlib.Path,required=True);p.add_argument('--q30',type=pathlib.Path,required=True);p.add_argument('--out',type=pathlib.Path,required=True);a=p.parse_args();O=a.out.resolve();O.mkdir(parents=True,exist_ok=False)
EX=R/'target/debug/examples/rust_joint_dev';SNP=R/'target/debug/examples/isolated_snp_gvcf_dev';IV='chr1:301-750';checks=[];guards=[]
def run(args):return subprocess.run(list(map(str,args)),capture_output=True,text=True,env={'PATH':''},timeout=180)
def ok(args):
 r=run(args);assert r.returncode==0,(args,r.stderr)
def rows(p):return [x for x in p.read_text().splitlines() if not x.startswith('#')]
def snap():return {str(p):hashlib.sha256(p.read_bytes()).hexdigest() for p in O.rglob('*') if p.is_file()}
for n in [3,4,5]:
 for c in [1,2]:
  f=a.prepared.resolve()/f'n{n}_c{c}';d=O/f'n{n}_c{c}';d.mkdir();ref=f/'ref.fa';names=['Z','M','H','D','A'][:n];bams=[f/(s+'.bam') for s in names];sources=[]
  for i,name in enumerate(names):
   out=d/(name+'.g.vcf');ok([SNP,bams[i],ref,IV,out] if i<c else [EX,'reference',ref,bams[i],IV,out]);assert rows(out)==rows(f/(name+'.original.g.vcf'));sources.append(out);checks.append(f'{n}-{c}-{name}-gvcf')
  for mode in ['merge','joint']:
   out=d/(mode+'.vcf');ok([EX,mode,ref,out,*sources]);assert rows(out)==rows(f/(''.join(map(str,range(n)))+'.original.'+mode+'.vcf'));checks.append(f'{n}-{c}-{mode}')
  out=d/'direct.vcf';ok([EX,'bam',ref,out,IV,'--contributors',c,*bams]);assert rows(out)==rows(d/'joint.vcf');checks.append(f'{n}-{c}-direct')
f=a.q30.resolve()/'c2';ref=a.prepared.resolve()/'n5_c2/ref.fa';bams=[f/(s+'.bam') for s in ['Z','M','H','D','A']]
for role,index in [('snp',0),('reference',4)]:
 for kind in ['q29','q31','q39','within-read','between-reads']:
  bad=O/(role+'-'+kind+'.bam')
  with pysam.AlignmentFile(str(bams[index]),'rb') as src,pysam.AlignmentFile(str(bad),'wb',header=src.header) as dst:
   for i,r in enumerate(src):
    q=[int(kind[1:]) if kind.startswith('q') else 30]*r.query_length
    if kind=='within-read':q[len(q)//2]=40
    if kind=='between-reads' and i==1:q=[40]*len(q)
    r.query_qualities=q;dst.write(r)
  for existing in [False,True]:
   out=O/f'{role}-{kind}-{existing}.vcf'
   if existing:out.write_text('preserve existing output\n')
   inputs=list(bams);inputs[index]=bad;before=snap();r=run([EX,'bam',ref,out,IV,'--contributors',2,*inputs]);assert r.returncode==2 and not r.stdout and snap()==before,(role,kind,r.returncode,r.stderr);guards.append({'role':role,'kind':kind,'existing':existing,'error':r.stderr.strip()})
(O/'results.json').write_text(json.dumps({'q40_comparisons':checks,'quality_guards':guards},indent=2)+'\n');print(len(checks),'Q40 comparisons;',len(guards),'quality guards passed')
