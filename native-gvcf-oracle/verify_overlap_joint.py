#!/usr/bin/env python3
"""Untouched producer overlap: full Rust merge/joint against independent original commands."""
import argparse, hashlib, json, pathlib, subprocess
R=pathlib.Path(__file__).resolve().parents[1]
p=argparse.ArgumentParser();p.add_argument('--prepared',type=pathlib.Path,required=True);p.add_argument('--out',type=pathlib.Path,required=True);a=p.parse_args()
F=a.prepared.resolve();O=a.out.resolve();O.mkdir(parents=True,exist_ok=False)
J=R/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar'
PIN='882e180707e0e6887885853fc486fa54098620fe9a80bdcdaaa655c7e3861365';assert hashlib.sha256(J.read_bytes()).hexdigest()==PIN
EX=R/'target/debug/examples/native_overlap_joint_dev';MERGE=R/'target/debug/examples/native_overlap_merge_dev';manifest=json.loads((F/'prepared.json').read_text());reports=[];refusals=[]
def run(cmd,env=None):return subprocess.run(list(map(str,cmd)),capture_output=True,text=True,timeout=120,env=env)
def ok(cmd,env=None):
 r=run(cmd,env);assert r.returncode==0,(cmd,r.stderr[-3000:])
def rows(p):return [l for l in p.read_text().splitlines() if not l.startswith('#')]
def java(tool,d,*args):ok(['java','-XX:-UsePerfData','-Xmx512m','-jar',J,tool,'-R',d/'ref.fa',*args])
def snap():return {str(p):p.read_bytes() for p in O.rglob('*') if p.is_file()}
def reject(name,d,pa,pb,dest=None,command=None):
 dest=dest or O/(name+'.vcf');before=snap();r=run((command or [EX])+[d/'ref.fa',pa,pb,dest],{'PATH':''});assert r.returncode==2 and snap()==before,(name,r.returncode,r.stderr);refusals.append(dict(case=name,error=r.stderr.strip()))
for name in ['deletion_A','deletion_B','deletion_A_strand']:
 d=F/name;c=manifest[name];out=O/name;out.mkdir();results=[]
 for n,h in c['hashes'].items():assert hashlib.sha256((d/n).read_bytes()).hexdigest()==h
 for order in ['AB','BA']:
  pa,pb=[d/(s+'.g.vcf') for s in order];m=out/(order+'.original.g.vcf');g=out/(order+'.original.vcf');rm=out/(order+'.rust.vcf');jg=out/(order+'.java-on-rust.vcf')
  java('CombineGVCFs',d,'-V',pa,'-V',pb,'-O',m);java('GenotypeGVCFs',d,'-V',m,'-O',g)
  ok([MERGE,d/'ref.fa',pa,pb,rm],{'PATH':''});assert rows(rm)==rows(m),(name,order,'merge')
  java('GenotypeGVCFs',d,'-V',rm,'-O',jg);assert rows(jg)==rows(g),(name,order,'downstream')
  joint=out/(order+'.joint.vcf');ok([EX,d/'ref.fa',pa,pb,joint],{'PATH':''});assert rows(joint)==rows(g),(name,order,'Rust final',rows(joint),rows(g))
  overlap=next(l.split('\t') for l in rows(rm) if l.split('\t')[1]=='452');assert overlap[3:5]==['C','A,*,<NON_REF>']
  for s in overlap[9:]:
   v=dict(zip(overlap[8].split(':'),s.split(':')));assert len(v['AD'].split(','))==4 and len(v['PL'].split(','))==10
  final=rows(g);assert len(final)==2 and [l.split('\t')[1] for l in final]==['451','452'];assert final[1].split('\t')[4]=='A,*'
  reject(name+order+'-existing',d,pa,pb,rm)
  reject(name+order+'-old-joint',d,pa,pb,command=[R/'target/debug/examples/native_deletion_dev','joint'])
  results.append(dict(order=order,intermediate_rows=rows(rm),java_downstream_rows=final,rust_joint_rows=rows(joint)))
 for n,h in c['hashes'].items():assert hashlib.sha256((d/n).read_bytes()).hexdigest()==h
 reports.append(dict(case=name,kind='untouched original HaplotypeCaller; Rust merge and joint',hashes=c['hashes'],results=results));print(name,'AB/BA full merge and Java downstream exact',flush=True)
d=F/'deletion_A';bad=O/'negative';bad.mkdir()
for name in ['two-bases','star-source','phased','unknown','missing-sb','bad-pl','high-qd','low-confidence','late-corruption','duplicate','no-deletion']:
 ls=[]
 for l in (d/'A.g.vcf').read_text().splitlines():
  if not l.startswith('#') and l.split('\t')[4]!='<NON_REF>':
   f=l.split('\t');v=f[9].split(':')
   if name=='two-bases':f[3]='TCA'
   if name=='star-source':f[4]='*,<NON_REF>'
   if name=='phased':v[0]='0|1'
   if name=='unknown':f[7]+=';Unknown=1'
   if name=='missing-sb':f[8]=':'.join(f[8].split(':')[:-1]);v=v[:-1]
   if name=='bad-pl':v[4]='0,0,0'
   if name=='high-qd':v[3]='99';v[4]='999,0,999,1000,1000,2000'
   if name=='low-confidence':v[3]='1';v[4]='1,0,80,90,100,120'
   if name=='no-deletion':f[3]='T';f[4]='C,<NON_REF>'
   f[9]=':'.join(v);l='\t'.join(f)
  ls.append(l)
 if name=='late-corruption':ls.append('chr1\tbroken')
 if name=='duplicate':ls.append(next(l for l in ls if not l.startswith('#')))
 path=bad/(name+'.g.vcf');path.write_text('\n'.join(ls)+'\n');reject(name,d,path,d/'B.g.vcf')
# Late failure after the valid anchor: no first-row partial publication.
for name,pl,expected in [('low-snp','1,0,80,90,100,120','star requires confident full retention'),('high-snp','1999,0,1999,2000,2000,4000','QD >=35')]:
 ls=[]
 for l in (d/'B.g.vcf').read_text().splitlines():
  if not l.startswith('#') and l.split('\t')[4]!='<NON_REF>':
   f=l.split('\t');v=f[9].split(':');v[3]='1' if name=='low-snp' else '99';v[4]=pl;f[9]=':'.join(v);l='\t'.join(f)
  ls.append(l)
 path=bad/(name+'.g.vcf');path.write_text('\n'.join(ls)+'\n');reject(name,d,d/'A.g.vcf',path);assert expected in refusals[-1]['error'],refusals[-1]
reject('same-sample',d,d/'A.g.vcf',d/'A.g.vcf')
for suffix in ['.g.vcf','.vcf.gz','.gvcf','']:reject('suffix'+suffix,d,d/'A.g.vcf',d/'B.g.vcf',dest=O/('format'+suffix))
for suffix in ['.idx','.tbi','.csi']:
 dest=O/('side'+suffix+'.vcf');pathlib.Path(str(dest)+suffix).write_text('keep');reject('sidecar'+suffix,d,d/'A.g.vcf',d/'B.g.vcf',dest=dest)
(O/'verification.json').write_text(json.dumps(dict(jar_sha256=PIN,scope='strict native deletion/SNP overlap; Rust merge and Rust joint, Java oracle only',cases=reports,refusals=refusals),indent=2)+'\n');print('PASS 6 native comparisons;',len(refusals),'protection checks')
