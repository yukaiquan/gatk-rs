#!/usr/bin/env python3
"""Unmodified two-producer inputs; full intermediate and final command comparison."""
import argparse,hashlib,json,pathlib,subprocess
R=pathlib.Path(__file__).resolve().parents[1]
p=argparse.ArgumentParser();p.add_argument('--prepared',required=True,type=pathlib.Path);p.add_argument('--out',required=True,type=pathlib.Path);a=p.parse_args();F=a.prepared.resolve();O=a.out.resolve();O.mkdir(parents=True,exist_ok=False)
J=R/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar';PIN='882e180707e0e6887885853fc486fa54098620fe9a80bdcdaaa655c7e3861365';assert hashlib.sha256(J.read_bytes()).hexdigest()==PIN
manifest=json.loads((F/'prepared.json').read_text());reports=[]
def run(cmd,env=None,stdin=None):return subprocess.run(list(map(str,cmd)),input=stdin,capture_output=True,text=True,env=env,timeout=120)
def ok(cmd,env=None,stdin=None):
 r=run(cmd,env,stdin);assert r.returncode==0,(cmd,r.stderr[-3000:]);return r.stdout
def rows(p):return [l for l in p.read_text().splitlines() if not l.startswith('#')]
def variant(p):return next(l for l in rows(p) if l.split('\t')[4]!='<NON_REF>')
def info(line):return dict(x.split('=',1) for x in line.split('\t')[7].split(';'))
def java(tool,d,*args):
 r=run(['java','-XX:-UsePerfData','-Xmx512m','-jar',J,tool,'-R',d/'ref.fa',*args]);assert r.returncode==0,r.stderr[-3000:]
for name,c in manifest.items():
 d=F/name;out=O/name;out.mkdir()
 for n,h in c['hashes'].items():assert hashlib.sha256((d/n).read_bytes()).hexdigest()==h
 for exe,suffix,gold in [('native_combine_gvcfs_dev','g.vcf','original.g.vcf'),('native_joint_dev','vcf','original.vcf')]:
  for order in ['AB','BA']:
   dest=out/(order+'.'+suffix);ok([R/'target/debug/examples'/exe,d/'ref.fa',d/(order[0]+'.g.vcf'),d/(order[1]+'.g.vcf'),dest],{'PATH':''})
   assert rows(dest)==rows(d/gold),(name,exe,order,rows(dest),rows(d/gold))
  assert (out/('AB.'+suffix)).read_bytes()==(out/('BA.'+suffix)).read_bytes()
  before={p:p.read_bytes() for p in out.iterdir()};r=run([R/'target/debug/examples'/exe,d/'ref.fa',d/'A.g.vcf',d/'B.g.vcf',out/('AB.'+suffix)],{'PATH':''});assert r.returncode==2 and {p:p.read_bytes() for p in out.iterdir()}==before
 java('CombineGVCFs',d,'-V',d/'B.g.vcf','-V',d/'A.g.vcf','-O',out/'original-reverse.g.vcf')
 assert rows(out/'original-reverse.g.vcf')==rows(d/'original.g.vcf')
 java('GenotypeGVCFs',d,'-V',out/'AB.g.vcf','-O',out/'java-on-rust.vcf')
 assert rows(out/'java-on-rust.vcf')==rows(d/'original.vcf')
 ok([R/'upstream/csi-oracle-venv/bin/python','-c','import pysam,sys;v=pysam.VariantFile(sys.argv[1]);assert len(list(v))==1',out/'AB.vcf'])
 for n,h in c['hashes'].items():assert hashlib.sha256((d/n).read_bytes()).hexdigest()==h
 reports.append(dict(case=name,hashes=c['hashes'],producer_rows=[variant(d/'A.g.vcf'),variant(d/'B.g.vcf')],intermediate=variant(out/'AB.g.vcf'),final=variant(out/'AB.vcf'),intermediate_rows=len(rows(out/'AB.g.vcf')),reverse_exact=True,java_on_rust_exact=True,empty_runtime_PATH=True))
# These original producer cases distinguish pooling from selecting or averaging sample annotations.
by={c['case']:c for c in reports}
assert info(by['opposed_strands']['final'])['FS']=='0.000'
q=by['unequal_quality'];bv=info(q['producer_rows'][1])['BaseQRankSum'];assert float(bv)<0 and info(q['intermediate'])['BaseQRankSum']=='0.00'
assert info(q['final'])['FS']=='39.549' and info(q['final'])['ExcessHet']=='1.7609'
# Negative copies are explicitly separate from the unmodified producer evidence.
d=F/'both_forward';base=(d/'B.g.vcf').read_text();bad=[]
for name in ['different_alt','different_site','phased','missing_sb','unknown_annotation']:
 out=O/('reject-'+name);out.mkdir();ls=[]
 for line in base.splitlines():
  if not line.startswith('#') and line.split('\t')[4]!='<NON_REF>':
   f=line.split('\t')
   if name=='different_alt':f[4]='C,<NON_REF>'
   if name=='different_site':f[1]=str(int(f[1])+1)
   if name=='phased':f[9]=f[9].replace('0/1','0|1')
   if name=='missing_sb':f[8]=':'.join(f[8].split(':')[:-1]);f[9]=':'.join(f[9].split(':')[:-1])
   if name=='unknown_annotation':f[7]+=';Unknown=1'
   line='\t'.join(f)
  ls.append(line)
 path=out/'B.g.vcf';path.write_text('\n'.join(ls)+'\n');before=set(out.iterdir())
 for exe,suffix in [('native_combine_gvcfs_dev','g.vcf'),('native_joint_dev','vcf')]:
  r=run([R/'target/debug/examples'/exe,d/'ref.fa',d/'A.g.vcf',path,out/('new.'+suffix)],{'PATH':''});assert r.returncode==2 and set(out.iterdir())==before,(name,exe,r.stderr)
 bad.append(name)
(O/'verification.json').write_text(json.dumps(dict(jar_sha256=PIN,cases=reports,refused=bad,comparison='All intermediate and final data rows byte-exact; headers intentionally distinct; original producer inputs unchanged'),indent=2)+'\n')
print('3 native two-contributor pairs: complete intermediate/final rows, both orders, Java-on-Rust; 5 input and 6 no-clobber refusals')
