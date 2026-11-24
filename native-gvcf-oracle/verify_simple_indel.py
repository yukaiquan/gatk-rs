#!/usr/bin/env python3
"""Untouched simple indels: exact supported insertion rows, explicit deletion/star blocker."""
import argparse,hashlib,json,pathlib,subprocess
R=pathlib.Path(__file__).resolve().parents[1];p=argparse.ArgumentParser();p.add_argument('--prepared',type=pathlib.Path,required=True);p.add_argument('--out',type=pathlib.Path,required=True);a=p.parse_args();F=a.prepared.resolve();O=a.out.resolve();O.mkdir(parents=True,exist_ok=False)
J=R/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar';PIN='882e180707e0e6887885853fc486fa54098620fe9a80bdcdaaa655c7e3861365';assert hashlib.sha256(J.read_bytes()).hexdigest()==PIN
EX=R/'target/debug/examples/native_insertion_dev';manifest=json.loads((F/'prepared.json').read_text());reports=[];refusals=[]
def run(cmd,env=None):return subprocess.run(list(map(str,cmd)),capture_output=True,text=True,timeout=120,env=env)
def ok(cmd,env=None):
 r=run(cmd,env);assert r.returncode==0,(cmd,r.stderr[-3000:]);return r.stdout
def rows(p):return [l for l in p.read_text().splitlines() if not l.startswith('#')]
def java(tool,d,*args):ok(['java','-XX:-UsePerfData','-Xmx512m','-jar',J,tool,'-R',d/'ref.fa',*args])
def snap():return {str(p):p.read_bytes() for p in O.rglob('*') if p.is_file()}
def reject(name,d,pa,pb,mode='joint',dest=None,expected=None):
 dest=dest or O/(name+'.vcf');before=snap();r=run([EX,mode,d/'ref.fa',pa,pb,dest],{'PATH':''});assert r.returncode==2 and snap()==before,(name,r.returncode,r.stderr);assert expected is None or expected in r.stderr,(name,r.stderr);refusals.append(dict(case=name,mode=mode,error=r.stderr.strip()))
for name,c in manifest.items():
 d=F/name;out=O/name;out.mkdir();results=[]
 for n,h in c['hashes'].items():assert hashlib.sha256((d/n).read_bytes()).hexdigest()==h
 for order in ['AB','BA']:
  m=out/(order+'.original.g.vcf');g=out/(order+'.original.vcf')
  java('CombineGVCFs',d,'-V',d/(order[0]+'.g.vcf'),'-V',d/(order[1]+'.g.vcf'),'-O',m);java('GenotypeGVCFs',d,'-V',m,'-O',g)
  if name.startswith('insertion'):
   rm=out/(order+'.merged.vcf');r=out/(order+'.rust.vcf')
   for mode,dest in [('merge',rm),('joint',r)]:
    ok([EX,mode,d/'ref.fa',d/(order[0]+'.g.vcf'),d/(order[1]+'.g.vcf'),dest],{'PATH':''});reject(name+order+'-existing-'+mode,d,d/'A.g.vcf',d/'B.g.vcf',mode,dest,'exists')
   assert rows(rm)==rows(m),(name,order,'merge');assert rows(r)==rows(g),(name,order,'joint',rows(r),rows(g))
   java('GenotypeGVCFs',d,'-V',rm,'-O',out/(order+'.java-on-rust.vcf'));assert rows(out/(order+'.java-on-rust.vcf'))==rows(g)
   ok([R/'upstream/csi-oracle-venv/bin/python','-c',"import pysam,sys;v=pysam.VariantFile(sys.argv[1]);assert list(v.header.samples)==['A','B'];rs=list(v);assert len(rs)==1;assert rs[0].ref=='T' and rs[0].alts==('TC',);assert all(len(s['AD'])==2 and len(s['PL'])==3 for s in rs[0].samples.values())",r])
   # Old SNP entry must still reject insertions, not silently select a SNP prior.
   before=snap();rr=run([R/'target/debug/examples/native_many_joint_dev','joint',d/'ref.fa',d/'A.g.vcf',d/'B.g.vcf',out/(order+'.old.vcf')],{'PATH':''});assert rr.returncode==2 and snap()==before
  else:
   # Even an isolated deletion emits a spanning-deletion record on the next base.
   star=[l for l in rows(m) if '*' in l.split('\t')[4].split(',')];assert star,(name,rows(m));assert len(rows(g))==1
   for mode in ['merge','joint']:reject(name+'-'+order,d,d/(order[0]+'.g.vcf'),d/(order[1]+'.g.vcf'),mode)
  results.append(dict(order=order,original_intermediate=rows(m),original_final=rows(g),rust_supported=name.startswith('insertion')))
 for n,h in c['hashes'].items():assert hashlib.sha256((d/n).read_bytes()).hexdigest()==h
 reports.append(dict(case=name,hashes=c['hashes'],results=results));print(name,'exact insertion pipeline' if name.startswith('insertion') else 'native star blocker; refused',flush=True)
# Modified rejection fixtures never replace the untouched native source evidence.
d=F/'insertion_single';bad=O/'negative';bad.mkdir()
for name in ['snp','two-bases','repeat-anchor','phased','missing-sb','unknown','high-qd','late-corruption','reverse-records','duplicate']:
 ls=[]
 for l in (d/'A.g.vcf').read_text().splitlines():
  if not l.startswith('#') and l.split('\t')[4]!='<NON_REF>':
   f=l.split('\t');v=f[9].split(':')
   if name=='snp':f[4]='C,<NON_REF>'
   if name=='two-bases':f[4]='TCG,<NON_REF>'
   if name=='repeat-anchor':f[4]='TT,<NON_REF>'
   if name=='phased':v[0]='0|1'
   if name=='missing-sb':f[8]=':'.join(f[8].split(':')[:-1]);v=v[:-1]
   if name=='unknown':f[7]+=';Unknown=1'
   if name=='high-qd':v[3]='99';v[4]='999,0,999,1000,1000,2000'
   f[9]=':'.join(v);l='\t'.join(f)
  ls.append(l)
 if name=='late-corruption':ls.append('chr1\tbroken')
 if name=='reverse-records':ls=[l for l in ls if l.startswith('#')]+list(reversed([l for l in ls if not l.startswith('#')]))
 if name=='duplicate':ls.append(next(l for l in ls if not l.startswith('#')))
 path=bad/(name+'.g.vcf');path.write_text('\n'.join(ls)+'\n')
 for mode in (['joint'] if name=='high-qd' else ['merge','joint']):reject(name,d,path,d/'B.g.vcf',mode,expected='QD >=35' if name=='high-qd' else None)
# A distant second valid insertion reaches the count guard (not the proximity guard).
seq=''.join((d/'ref.fa').read_text().splitlines()[1:]);paths=[]
for sample in ['A','B']:
 ls=(d/(sample+'.g.vcf')).read_text().splitlines();ref=ls[-1].split('\t');assert ref[4]=='<NON_REF>' and ref[7]=='END=610'
 if sample=='A':
  pre=ref.copy();pre[1]='611';pre[3]=seq[610];pre[7]='END=900';ls.append('\t'.join(pre))
  v=next(l.split('\t') for l in ls if not l.startswith('#') and l.split('\t')[4]!='<NON_REF>');v[1]='901';v[3]=seq[900];v[4]=v[3]+'ACGT'[('ACGT'.index(v[3])+1)%4]+',<NON_REF>';ls.append('\t'.join(v))
  ref[1]='902';ref[3]=seq[901]
 else:ref[1]='611';ref[3]=seq[610]
 ref[7]='END=960';ls.append('\t'.join(ref));path=bad/('two-sites-'+sample+'.g.vcf');path.write_text('\n'.join(ls)+'\n');paths.append(path)
for mode in ['merge','joint']:reject('two-sites',d,*paths,mode,expected='exactly one isolated insertion')
dual=F/'insertion_dual';path=bad/'different-insertion.g.vcf';path.write_text((dual/'B.g.vcf').read_text().replace('TC,<NON_REF>','TG,<NON_REF>'))
for mode in ['merge','joint']:reject('different-insertion',dual,dual/'A.g.vcf',path,mode,expected='different ALT')
for suffix in ['.g.vcf','.vcf.gz','.gvcf','']:reject('suffix'+suffix,d,d/'A.g.vcf',d/'B.g.vcf',dest=O/('format'+suffix))
for suffix in ['.idx','.tbi','.csi']:
 dest=O/('side'+suffix+'.vcf');pathlib.Path(str(dest)+suffix).write_text('keep');reject('sidecar'+suffix,d,d/'A.g.vcf',d/'B.g.vcf',dest=dest)
(O/'verification.json').write_text(json.dumps(dict(jar_sha256=PIN,cases=reports,refusals=refusals,scope='4 supported insertion comparisons; 4 original deletion/star diagnostics; complete data rows; source hashes unchanged'),indent=2)+'\n');print('PASS',len(refusals),'protection checks')
