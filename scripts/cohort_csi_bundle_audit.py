#!/usr/bin/env python3
"""Frozen native 3/4/5-sample files through installed CSI bundle command."""
import argparse,gzip,hashlib,json,pathlib,subprocess,resource,signal
import pysam
R=pathlib.Path(__file__).resolve().parents[1];p=argparse.ArgumentParser();p.add_argument('--bin',required=True,type=pathlib.Path);p.add_argument('--out',required=True,type=pathlib.Path);a=p.parse_args();B=a.bin.resolve();O=a.out.resolve();O.mkdir(parents=True,exist_ok=False)
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest();rows=lambda t:[l for l in t.splitlines() if not l.startswith('#')];jobs=[];checks=[];guards=[]
m=json.loads((R/'docs/combine-three-cli-results.json').read_text())
for c in m['checks']:
 name,key=c['case'],c['order'];ref=R/'tests/work/three-native'/name/'ref.fa';assert sha(ref)==m['input_hashes'][str(ref)]
 for producer,src in [('original',R/'tests/work/three-native-verify'/name/(key+'.original.g.vcf')),('rust',R/'tests/work/combine-three-cli-v1'/(name+'-'+key)/'merged.g.vcf')]:
  assert rows(src.read_text())==c['merged_rows'];jobs.append((3,name+'-'+key+'-'+producer,ref,src,c['internal_final_rows']))
m=json.loads((R/'tests/work/cohort-native-final/verification.json').read_text())
for c in m['cases']:
 name=c['case'];n=len(c['samples']);ref=R/'tests/work/cohort-native'/name/'ref.fa';assert sha(ref)==c['hashes']['ref.fa']
 for x in c['results']:
  key=x['order']
  for producer,src in [('original',R/'tests/work/cohort-native-final'/name/(key+'.original.g.vcf')),('rust',R/'tests/work/core-cohort-cli-v3'/(name+'-'+key)/'merged.g.vcf')]:
   assert rows(src.read_text())==x['intermediate_rows'];jobs.append((n,name+'-'+key+'-'+producer,ref,src,x['final_rows']))
def run(c,pre=None):return subprocess.run(list(map(str,c)),env={'PATH':''},cwd='/tmp',capture_output=True,text=True,preexec_fn=pre)
def cmd(n,ref,src,out,csi=False):return [B,'GenotypeGVCFs','--rust-experimental','true',*(['--rust-three-sample','true'] if n==3 else ['--rust-cohort-size',str(n)]),'-R',ref,'-V',src,'-O',out,'--rust-output-bundle','CSI']+(['--rust-index-format','CSI'] if csi else [])
def clean(d):assert not list(d.glob('.gatk-workflow-stage-*'))
def verify(out,expected):
 assert sorted(p.name for p in out.iterdir())==['final.vcf.gz','final.vcf.gz.csi']
 actual=rows(gzip.decompress((out/'final.vcf.gz').read_bytes()).decode());assert actual==expected
 f=expected[0].split('\t');pos=int(f[1])
 with pysam.TabixFile(str(out/'final.vcf.gz'),index=str(out/'final.vcf.gz.csi')) as t:assert list(t.fetch(f[0],pos-1,pos))==expected;assert list(t.fetch(f[0],0,1))==[]
for n,name,ref,src,expected in jobs:
 d=O/name;d.mkdir()
 for transport in ['plain'] if n==3 else ['plain','TBI','CSI']:
  inp=src
  if transport!='plain':
   inp=d/(transport+'.g.vcf.gz');pysam.tabix_compress(str(src),str(inp));assert gzip.decompress(inp.read_bytes())==src.read_bytes();q=run([B,'IndexFeatureFile','-I',inp]+(['--rust-index-format','CSI'] if transport=='CSI' else []));assert q.returncode==0,q.stderr
  out=d/transport;q=run(cmd(n,ref,inp,out,transport=='CSI'));assert q.returncode==0,(name,q.stderr);verify(out,expected);clean(d)
  before={p.name:sha(p) for p in out.iterdir()};q=run(cmd(n,ref,inp,out,transport=='CSI'));assert q.returncode!=0 and before=={p.name:sha(p) for p in out.iterdir()};guards.append(name+transport+'-existing');clean(d)
  checks.append({'samples':n,'case':name,'transport':transport,'input_sha256':sha(src),'final_data_sha256':hashlib.sha256(('\n'.join(expected)+'\n').encode()).hexdigest()})
for n in [3,4,5]:
 _,name,ref,src,expected=next(j for j in jobs if j[0]==n);d=O/('negative-'+str(n));d.mkdir()
 for kind in ['late','missing-column','duplicate-sample']:
  t=src.read_text();ls=t.splitlines()
  if kind=='late':t+='broken\n'
  elif kind=='missing-column':
   i=next(i for i,l in enumerate(ls) if not l.startswith('#') and ',<NON_REF>' in l);ls[i]='\t'.join(ls[i].split('\t')[:-1]);t='\n'.join(ls)+'\n'
  else:
   i=next(i for i,l in enumerate(ls) if l.startswith('#CHROM'));f=ls[i].split('\t');f[-1]=f[-2];ls[i]='\t'.join(f);t='\n'.join(ls)+'\n'
  bad=d/(kind+'.g.vcf');bad.write_text(t);out=d/kind;q=run(cmd(n,ref,bad,out));assert q.returncode!=0 and not out.exists();guards.append(str(n)+kind);clean(d)
 def limited():signal.signal(signal.SIGXFSZ,signal.SIG_IGN);resource.setrlimit(resource.RLIMIT_FSIZE,(64,64))
 out=d/'write-failure';q=run(cmd(n,ref,src,out),limited);assert q.returncode!=0 and not out.exists();guards.append(str(n)+'write-failure');clean(d)
 out=d/'empty';out.mkdir();q=run(cmd(n,ref,src,out));assert q.returncode!=0 and not list(out.iterdir());guards.append(str(n)+'empty')
 for flag in [['--create-output-variant-index','false'],['--create-output-variant-index','true'],['--rust-indexed-reference','true']]:
  out=d/('option'+str(len(guards)));q=run(cmd(n,ref,src,out)+flag);assert q.returncode!=0 and not out.exists();guards.append(str(n)+str(flag));clean(d)
 out=d/'race';ps=[subprocess.Popen(list(map(str,cmd(n,ref,src,out))),cwd='/tmp',env={'PATH':''},stdout=subprocess.PIPE,stderr=subprocess.PIPE) for _ in range(2)]
 for q in ps:q.communicate()
 assert sorted(q.returncode for q in ps)==[0,2];verify(out,expected);guards.append(str(n)+'race');clean(d)
 if n==3:
  for transport in ['TBI','CSI']:
   z=d/(transport+'.g.vcf.gz');pysam.tabix_compress(str(src),str(z));q=run([B,'IndexFeatureFile','-I',z]+(['--rust-index-format','CSI'] if transport=='CSI' else []));assert q.returncode==0,q.stderr
   out=d/(transport+'-closed');q=run(cmd(n,ref,z,out,transport=='CSI'));assert q.returncode!=0 and not out.exists();guards.append('three-compressed-'+transport);clean(d)
 else:
  z=d/'broken.g.vcf.gz';pysam.tabix_compress(str(src),str(z));q=run([B,'IndexFeatureFile','-I',z,'--rust-index-format','CSI']);assert q.returncode==0,q.stderr
  idx=pathlib.Path(str(z)+'.csi');idx.write_bytes(idx.read_bytes()[:-28]);out=d/'broken-csi';q=run(cmd(n,ref,z,out,True));assert q.returncode!=0 and not out.exists();guards.append(str(n)+'csi-eof');clean(d)
 _,_,ref,src,_=next(j for j in jobs if j[0]==n);out=d/'six-closed';q=run(cmd(6,ref,src,out));assert q.returncode!=0 and not out.exists();guards.append(str(n)+'six-closed')
report={'checks':checks,'guards':guards,'race_bundles':3,'HTSlib_queries':2*(len(checks)+3),'binary_sha256':sha(B),'runtime_PATH':'','scope':'existing native single-SNP profiles, no statistics changes; 3 input plain only'}
(O/'results.json').write_text(json.dumps(report,indent=2)+'\n');print('PASS',len(checks),'bundles + 3 race winners;',report['HTSlib_queries'],'CSI queries;',len(guards),'guards')
