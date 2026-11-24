#!/usr/bin/env python3
"""Independent native distinct-ALT merge entry vs complete original rows."""
import argparse,json,pathlib,subprocess,hashlib
R=pathlib.Path(__file__).resolve().parents[1];p=argparse.ArgumentParser();p.add_argument('--out',required=True,type=pathlib.Path);p.add_argument('--prepared',type=pathlib.Path,default=R/'tests/work/distinct-alt');a=p.parse_args();O=a.out.resolve();O.mkdir(parents=True,exist_ok=False)
F=a.prepared.resolve();manifest=json.loads((F/'prepared.json').read_text());J=R/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar';PIN='882e180707e0e6887885853fc486fa54098620fe9a80bdcdaaa655c7e3861365';assert hashlib.sha256(J.read_bytes()).hexdigest()==PIN
EX=R/'target/debug/examples/native_distinct_merge_dev';JOINT=R/'target/debug/examples/native_joint_dev'
def run(cmd,env=None):return subprocess.run(list(map(str,cmd)),capture_output=True,text=True,env=env,timeout=120)
def ok(cmd,env=None):
 r=run(cmd,env);assert r.returncode==0,(cmd,r.stderr[-3000:]);return r.stdout
def rows(p):return [l for l in p.read_text().splitlines() if not l.startswith('#')]
def java(tool,d,*args):ok(['java','-XX:-UsePerfData','-Xmx512m','-jar',J,tool,'-R',d/'ref.fa',*args])
report=[]
for name,c in manifest.items():
 d=F/name;out=O/name;out.mkdir()
 for n,h in c['hashes'].items():assert hashlib.sha256((d/n).read_bytes()).hexdigest()==h
 for order in ['AB','BA']:
  original=out/(order+'.original.g.vcf');rust=out/(order+'.rust.g.vcf')
  java('CombineGVCFs',d,'-V',d/(order[0]+'.g.vcf'),'-V',d/(order[1]+'.g.vcf'),'-O',original)
  ok([EX,d/'ref.fa',d/(order[0]+'.g.vcf'),d/(order[1]+'.g.vcf'),rust],{'PATH':''});assert rows(rust)==rows(original),(name,order,rows(rust),rows(original))
  java('GenotypeGVCFs',d,'-V',rust,'-O',out/(order+'.java.vcf'));assert rows(out/(order+'.java.vcf'))==rows(d/'original.vcf')
  before={p:p.read_bytes() for p in out.iterdir()};r=run([EX,d/'ref.fa',d/'A.g.vcf',d/'B.g.vcf',rust],{'PATH':''});assert r.returncode==2 and {p:p.read_bytes() for p in out.iterdir()}==before
  r=run([JOINT,d/'ref.fa',d/(order[0]+'.g.vcf'),d/(order[1]+'.g.vcf'),out/(order+'.forbidden.vcf')],{'PATH':''});assert r.returncode==2 and 'different ALT' in r.stderr and {p:p.read_bytes() for p in out.iterdir()}==before
  report.append(dict(case=name,order=order,rows=rows(rust),java_final=rows(out/(order+'.java.vcf')),input_hashes=c['hashes']))
 assert (out/'AB.rust.g.vcf').read_bytes()==(out/'BA.rust.g.vcf').read_bytes()
 for n,h in c['hashes'].items():assert hashlib.sha256((d/n).read_bytes()).hexdigest()==h
# Separate diagnostic: identical block partitions force initial iterator tie handling.
# These copies are NOT called unmodified producer evidence.
d=F/'distinct_alt';diag=O/'equal-start-diagnostic';diag.mkdir()
a_lines=(d/'A.g.vcf').read_text().splitlines();b_lines=(d/'B.g.vcf').read_text().splitlines()
b_snp=next(l for l in b_lines if not l.startswith('#') and l.split('\t')[4]!='<NON_REF>')
b_copy=[l for l in b_lines if l.startswith('#')]+[b_snp if l.split('\t')[4]!='<NON_REF>' else l for l in a_lines if not l.startswith('#')]
(diag/'B.g.vcf').write_text('\n'.join(b_copy)+'\n');paths={'A':d/'A.g.vcf','B':diag/'B.g.vcf'};diagnostic=[]
for order in ['AB','BA']:
 original=diag/(order+'.original.g.vcf');rust=diag/(order+'.rust.g.vcf')
 java('CombineGVCFs',d,'-V',paths[order[0]],'-V',paths[order[1]],'-O',original)
 ok([EX,d/'ref.fa',paths[order[0]],paths[order[1]],rust],{'PATH':''});assert rows(rust)==rows(original)
 java('GenotypeGVCFs',d,'-V',original,'-O',diag/(order+'.original.vcf'))
 java('GenotypeGVCFs',d,'-V',rust,'-O',diag/(order+'.rust.vcf'));assert rows(diag/(order+'.rust.vcf'))==rows(diag/(order+'.original.vcf'))
 diagnostic.append(dict(order=order,rows=rows(rust),java_final=rows(diag/(order+'.rust.vcf'))))
assert next(l for l in diagnostic[0]['rows'] if l.split('\t')[1]=='451').split('\t')[4]!=next(l for l in diagnostic[1]['rows'] if l.split('\t')[1]=='451').split('\t')[4]

# New mode must not accept other profiles or publish partial outputs.
d=F/'distinct_alt';base=(d/'B.g.vcf').read_text();refusals=[]
for name in ['same_alt','indel','missing_sb','unknown','reverse','phased']:
 out=O/('bad-'+name);out.mkdir();ls=[]
 for l in base.splitlines():
  if not l.startswith('#') and l.split('\t')[4]!='<NON_REF>':
   f=l.split('\t')
   if name=='same_alt':f[4]='A,<NON_REF>'
   if name=='indel':f[4]='TC,<NON_REF>'
   if name=='missing_sb':f[8]=':'.join(f[8].split(':')[:-1]);f[9]=':'.join(f[9].split(':')[:-1])
   if name=='unknown':f[7]+=';Unknown=1'
   if name=='phased':f[9]=f[9].replace('0/1','0|1')
   l='\t'.join(f)
  ls.append(l)
 if name=='reverse':ls=[l for l in ls if l.startswith('#')]+list(reversed([l for l in ls if not l.startswith('#')]))
 path=out/'bad.g.vcf';path.write_text('\n'.join(ls)+'\n');before=set(out.iterdir());r=run([EX,d/'ref.fa',d/'A.g.vcf',path,out/'new.g.vcf'],{'PATH':''});assert r.returncode==2 and set(out.iterdir())==before;refusals.append(name)
for suffix in ['.idx','.tbi','.csi']:
 dest=O/('sidecar'+suffix+'.g.vcf');side=pathlib.Path(str(dest)+suffix);side.write_text('existing');before=set(O.iterdir());r=run([EX,d/'ref.fa',d/'A.g.vcf',d/'B.g.vcf',dest],{'PATH':''});assert r.returncode==2 and set(O.iterdir())==before and side.read_text()=='existing';refusals.append(suffix)
(O/'verification.json').write_text(json.dumps(dict(jar_sha256=PIN,cases=report,equal_start_diagnostic=diagnostic,refusals=refusals,scope='Rust merge rows exact; downstream Java final rows exact; Rust joint still refuses'),indent=2)+'\n');print('4 full native merge comparisons + original downstream final rows; 9 refusal shapes; overwrite and joint guards pass')
