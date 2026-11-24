#!/usr/bin/env python3
"""Actual unified explicit-profile entry versus untouched native producer/original commands."""
import argparse,hashlib,json,pathlib,subprocess
R=pathlib.Path(__file__).resolve().parents[1]
p=argparse.ArgumentParser();p.add_argument('--out',type=pathlib.Path,required=True);a=p.parse_args();O=a.out.resolve();O.mkdir(parents=True,exist_ok=False)
J=R/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar';PIN='882e180707e0e6887885853fc486fa54098620fe9a80bdcdaaa655c7e3861365';assert hashlib.sha256(J.read_bytes()).hexdigest()==PIN
EX=R/'target/debug/examples/native_joint_profiles_dev';profiles=['snp','insertion','deletion','deletion-snp'];reports=[];refusals=[];fixtures=[]
for folder in ['many-snp-expanded','simple-indel','overlap-native']:
 f=R/'tests/work'/folder;manifest=json.loads((f/'prepared.json').read_text())
 for name,c in manifest.items():
  profile='snp' if folder=='many-snp-expanded' else ('deletion-snp' if folder=='overlap-native' else name.split('_')[0]);fixtures.append((profile,name,f/name,c))
def run(cmd,env=None):return subprocess.run(list(map(str,cmd)),capture_output=True,text=True,timeout=120,env=env)
def ok(cmd,env=None):
 r=run(cmd,env);assert r.returncode==0,(cmd,r.stderr[-3000:]);return r.stdout
def rows(p):return [l for l in p.read_text().splitlines() if not l.startswith('#')]
def snap():return {str(p):p.read_bytes() for p in O.rglob('*') if p.is_file()}
def reject(name,args,expected=None):
 before=snap();r=run([EX,*args],{'PATH':''});assert r.returncode==2 and before==snap(),(name,r.returncode,r.stderr);assert expected is None or expected in r.stderr,(name,r.stderr);refusals.append(dict(case=name,error=r.stderr.strip()))
def java(tool,d,*args):ok(['java','-XX:-UsePerfData','-Xmx512m','-jar',J,tool,'-R',d/'ref.fa',*args])
assert 'deletion-snp' in ok([EX,'--help'],{'PATH':''})
for profile,name,d,c in fixtures:
 out=O/(profile+'-'+name);out.mkdir();results=[]
 for n,h in c['hashes'].items():assert hashlib.sha256((d/n).read_bytes()).hexdigest()==h
 for order in ['AB','BA']:
  pa,pb=[d/(s+'.g.vcf') for s in order];m=out/(order+'.original.g.vcf');g=out/(order+'.original.vcf');dest=out/(order+'.rust.vcf')
  java('CombineGVCFs',d,'-V',pa,'-V',pb,'-O',m);java('GenotypeGVCFs',d,'-V',m,'-O',g)
  args=[profile,d/'ref.fa',pa,pb,dest];ok([EX,*args],{'PATH':''});assert rows(dest)==rows(g),(name,order,rows(dest),rows(g));reject(name+order+'-existing',args,'exists')
  ok([R/'upstream/csi-oracle-venv/bin/python','-c',"import pysam,sys;v=pysam.VariantFile(sys.argv[1]);assert list(v.header.samples)==['A','B'];rs=list(v);assert len(rs)==int(sys.argv[2]);\nfor r in rs:\n assert r.alts!=('*',)\n for s in r.samples.values():\n  assert len(s['AD'])==len(r.alleles) and len(s['PL'])==len(r.alleles)*(len(r.alleles)+1)//2",dest,len(rows(g))])
  results.append(dict(order=order,final_rows=rows(dest)))
 for other in profiles:
  if other!=profile:reject(name+'-wrong-'+other,[other,d/'ref.fa',d/'A.g.vcf',d/'B.g.vcf',out/(other+'.vcf')])
 for n,h in c['hashes'].items():assert hashlib.sha256((d/n).read_bytes()).hexdigest()==h
 reports.append(dict(case=name,profile=profile,source='untouched original HaplotypeCaller',hashes=c['hashes'],results=results));print(profile,name,'AB/BA complete final rows exact',flush=True)
# Exercise each profile's failure and output contract through the unified binary.
for profile in profiles:
 _,name,d,c=next(x for x in fixtures if x[0]==profile);base=[profile,d/'ref.fa',d/'A.g.vcf',d/'B.g.vcf']
 for suffix in ['.g.vcf','.gvcf','.g.vcf.gz','.vcf.gz','']:
  reject(profile+'-suffix-'+suffix,base+[O/(profile+'-bad'+suffix)])
 for side in ['.idx','.tbi','.csi']:
  dest=O/(profile+side+'.vcf');pathlib.Path(str(dest)+side).write_text('keep');reject(profile+side,base+[dest])
 bad=O/(profile+'-corrupt.g.vcf');bad.write_text((d/'A.g.vcf').read_text()+'chr1\tbroken\n');reject(profile+'-late-corruption',[profile,d/'ref.fa',bad,d/'B.g.vcf',O/(profile+'-corrupt.vcf')])
 reject(profile+'-duplicate-sample',[profile,d/'ref.fa',d/'A.g.vcf',d/'A.g.vcf',O/(profile+'-duplicate.vcf')])
 reject(profile+'-missing-parent',base+[O/'missing'/('result-'+profile+'.vcf')])
# CLI errors are resolved before input reading; there is no guessed automatic profile.
for name,args in [('missing',[]),('unknown',['auto','missing','missing','missing',O/'unknown.vcf']),('case',['SNP','missing','missing','missing',O/'case.vcf']),('extra',['snp','missing','missing','missing',O/'extra.vcf','--extra'])]:reject(name,args)
# Separate modified diagnostics reach late inference failure after a valid deletion anchor.
for label,pl,gq,expected in [('late-low-snp','1,0,80,90,100,120','1','star requires confident full retention'),('late-high-snp','1999,0,1999,2000,2000,4000','99','QD >=35')]:
 d=R/'tests/work/overlap-native/deletion_A';ls=[]
 for l in (d/'B.g.vcf').read_text().splitlines():
  if not l.startswith('#') and l.split('\t')[4]!='<NON_REF>':
   f=l.split('\t');v=f[9].split(':');v[3]=gq;v[4]=pl;f[9]=':'.join(v);l='\t'.join(f)
  ls.append(l)
 bad=O/(label+'.g.vcf');bad.write_text('\n'.join(ls)+'\n');reject(label,['deletion-snp',d/'ref.fa',d/'A.g.vcf',bad,O/(label+'.vcf')],expected)
(O/'verification.json').write_text(json.dumps(dict(jar_sha256=PIN,cases=reports,refusals=refusals,scope='explicit profiles; unchanged native source contracts; Java only independent oracle'),indent=2)+'\n');print('PASS',len(fixtures)*2,'native comparisons;',len(refusals),'protection checks')
