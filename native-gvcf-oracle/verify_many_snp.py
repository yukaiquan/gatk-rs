#!/usr/bin/env python3
"""Actual mixed multi-site native CLI, pinned Java rows and all-or-nothing publication."""
import argparse,hashlib,json,pathlib,subprocess
R=pathlib.Path(__file__).resolve().parents[1]
p=argparse.ArgumentParser();p.add_argument('--prepared',required=True,type=pathlib.Path);p.add_argument('--out',required=True,type=pathlib.Path);a=p.parse_args();F=a.prepared.resolve();O=a.out.resolve();O.mkdir(parents=True,exist_ok=False)
J=R/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar';PIN='882e180707e0e6887885853fc486fa54098620fe9a80bdcdaaa655c7e3861365';assert hashlib.sha256(J.read_bytes()).hexdigest()==PIN
EX=R/'target/debug/examples/native_many_joint_dev';manifest=json.loads((F/'prepared.json').read_text());reports=[];refusals=[];expanded_diagnostics=[]
def run(cmd,env=None):return subprocess.run(list(map(str,cmd)),env=env,capture_output=True,text=True,timeout=120)
def ok(cmd,env=None):
 r=run(cmd,env);assert r.returncode==0,(cmd,r.stderr[-4000:]);return r.stdout
def rows(p):return [l for l in p.read_text().splitlines() if not l.startswith('#')]
def java(tool,d,*args):ok(['java','-XX:-UsePerfData','-Xmx512m','-jar',J,tool,'-R',d/'ref.fa',*args])
def snap(d):return {str(p):p.read_bytes() for p in d.rglob('*') if p.is_file()}
def reject(name,d,pa,pb,mode='joint',dest=None,expected=None):
 dest=dest or O/(name+'.vcf');before=snap(O);r=run([EX,mode,d/'ref.fa',pa,pb,dest],{'PATH':''});assert r.returncode==2 and snap(O)==before,(name,r.returncode,r.stderr);assert expected is None or expected in r.stderr,(name,r.stderr);refusals.append(dict(case=name,mode=mode,error=r.stderr.strip()))
for name,c in manifest.items():
 d=F/name;out=O/name;out.mkdir();results=[]
 for n,h in c['hashes'].items():assert hashlib.sha256((d/n).read_bytes()).hexdigest()==h
 for order in ['AB','BA']:
  m=out/(order+'.original.g.vcf');gold=out/(order+'.original.vcf');rm=out/(order+'.rust.vcf');actual=out/(order+'.final.vcf')
  java('CombineGVCFs',d,'-V',d/(order[0]+'.g.vcf'),'-V',d/(order[1]+'.g.vcf'),'-O',m);java('GenotypeGVCFs',d,'-V',m,'-O',gold)
  ok([EX,'merge',d/'ref.fa',d/(order[0]+'.g.vcf'),d/(order[1]+'.g.vcf'),rm],{'PATH':''});assert rows(rm)==rows(m),(name,order,'merge',next(((x,y) for x,y in zip(rows(m),rows(rm)) if x!=y),None))
  ok([EX,'joint',d/'ref.fa',d/(order[0]+'.g.vcf'),d/(order[1]+'.g.vcf'),actual],{'PATH':''});assert rows(actual)==rows(gold),(name,order,'joint',rows(actual),rows(gold))
  java('GenotypeGVCFs',d,'-V',rm,'-O',out/(order+'.java-on-rust.vcf'));assert rows(out/(order+'.java-on-rust.vcf'))==rows(gold)
  parsed=json.loads(ok([R/'upstream/csi-oracle-venv/bin/python','-c',"import pysam,sys,json;v=pysam.VariantFile(sys.argv[1]);assert list(v.header.samples)==['A','B'];rs=list(v);assert len(rs)==int(sys.argv[2]);\nfor r in rs:\n assert len(r.info['AC'])==len(r.alts)\n for s in r.samples.values():\n  assert len(s['AD'])==len(r.alleles) and len(s['PL'])==len(r.alleles)*(len(r.alleles)+1)//2\nprint(json.dumps([r.pos for r in rs]))",actual,len(c['profiles'])]));assert parsed==[451+250*k for k in range(len(c['profiles']))]
  for mode,path in [('merge',rm),('joint',actual)]:reject(name+'-'+order+'-existing-'+mode,d,d/'A.g.vcf',d/'B.g.vcf',mode,path,'exists')
  final=rows(actual);qds=[dict(t.split('=',1) for t in l.split('\t')[7].split(';'))['QD'] for l in final];high=[v for v,k in zip(qds,c['profiles']) if k=='high'];assert high==[r['info']['QD'] for r in manifest['high_five']['original_final']][:len(high)],(name,qds)
  results.append(dict(order=order,intermediate_sha256=hashlib.sha256(('\n'.join(rows(rm))+'\n').encode()).hexdigest(),intermediate_count=len(rows(rm)),intermediate_rows=rows(rm),final_rows=final,qd=qds))
 for n,h in c['hashes'].items():assert hashlib.sha256((d/n).read_bytes()).hexdigest()==h
 reports.append(dict(case=name,hashes=c['hashes'],profiles=c['profiles'],results=results));print(name,'all rows exact in both orders',flush=True)
# Negative copies are separate from untouched producer evidence.
d=F/'mixed_five';bad=O/'bad';bad.mkdir()
for name in ['late-depth','late-unknown','late-phased','late-indel','late-corruption','reversed','duplicate','single-high','distinct-high']:
 paths=[]
 for sample in ['A','B']:
  ls=[]
  for line in (d/(sample+'.g.vcf')).read_text().splitlines():
   if not line.startswith('#'):
    f=line.split('\t');pos=int(f[1]);v=f[9].split(':')
    if f[4]!='<NON_REF>' and ((pos==1451 and sample=='A') or (name=='single-high' and pos==701) or (name=='distinct-high' and pos==951)):
     info=dict(t.split('=',1) for t in f[7].split(';'))
     if name=='late-depth':v[1]='100,101,0';v[2]='201';v[5]='100,0,101,0';info['DP']='201';info['RAW_MQandDP']='723600,201'
     if name=='late-unknown':info['Unknown']='1'
     if name=='late-phased':v[0]='0|1'
     if name=='late-indel':f[4]=f[3]+'A,<NON_REF>'
     if name in ['single-high','distinct-high'] and pos==(701 if name=='single-high' else 951):v[3]='99';v[4]='999,0,999,1000,1000,2000'
     f[9]=':'.join(v);f[7]=';'.join(k+'='+val for k,val in info.items());line='\t'.join(f)
   ls.append(line)
  if name=='late-corruption':ls.append('chr1\tbroken')
  if name=='reversed':ls=[l for l in ls if l.startswith('#')]+list(reversed([l for l in ls if not l.startswith('#')]))
  if name=='duplicate':ls.append(next(l for l in ls if not l.startswith('#')))
  path=bad/(name+'-'+sample+'.g.vcf');path.write_text('\n'.join(ls)+'\n');paths.append(path)
 if name in ['single-high','distinct-high']:
  m=bad/(name+'.original.g.vcf');gold=bad/(name+'.original.vcf');actual=bad/(name+'.rust.vcf')
  java('CombineGVCFs',d,'-V',paths[0],'-V',paths[1],'-O',m);java('GenotypeGVCFs',d,'-V',m,'-O',gold)
  ok([EX,'joint',d/'ref.fa',*paths,actual],{'PATH':''});assert rows(actual)==rows(gold),(name,rows(actual),rows(gold))
  expanded_diagnostics.append(dict(case=name,kind='modified copies; formerly refused before native evidence',final_rows=rows(actual)))
  continue
 for mode in (['joint'] if name=='late-depth' else ['merge','joint']):
  reject(name,d,*paths,mode,expected=('DP 1..200' if name=='late-depth' else 'single-contributor' if name=='single-high' else 'QD >=35' if name=='distinct-high' else None))
# Valid contiguous six-site diagnostic input must reach the count guard.
d=F/'high_five';seq=''.join((d/'ref.fa').read_text().splitlines()[1:]);paths=[]
for sample in ['A','B']:
 lines=(d/(sample+'.g.vcf')).read_text().splitlines();data=[l.split('\t') for l in lines if not l.startswith('#')];ref=next(f for f in data if f[4]=='<NON_REF>');snp=next(f for f in data if f[4]!='<NON_REF>')
 for lo,hi in [(1611,1750),(1751,1751),(1752,1900)]:
  f=(snp if lo==1751 else ref).copy();f[1]=str(lo);f[3]=seq[lo-1]
  if lo==1751:f[4]='ACGT'[('ACGT'.index(f[3])+1)%4]+',<NON_REF>'
  else:f[7]='END='+str(hi)
  lines.append('\t'.join(f))
 path=bad/('six-'+sample+'.g.vcf');path.write_text('\n'.join(lines)+'\n');paths.append(path)
for mode in ['merge','joint']:reject('six-sites',d,*paths,mode,expected='one to five')
for suffix in ['.g.vcf','.vcf.gz','.gvcf','']:
 reject('suffix'+suffix,d,d/'A.g.vcf',d/'B.g.vcf',dest=O/('format'+suffix))
for suffix in ['.idx','.tbi','.csi']:
 dest=O/('side'+suffix+'.vcf');pathlib.Path(str(dest)+suffix).write_text('keep');reject('sidecar'+suffix,d,d/'A.g.vcf',d/'B.g.vcf',dest=dest)
reject('unknown-mode',d,d/'A.g.vcf',d/'B.g.vcf',mode='other')
(O/'verification.json').write_text(json.dumps(dict(jar_sha256=PIN,cases=reports,refusals=refusals,expanded_diagnostics=expanded_diagnostics,scope='Full intermediate/final rows exact; 3..5 native sites; unchanged producer inputs; empty Rust runtime PATH; header provenance differs'),indent=2)+'\n');print('PASS',len(reports)*2,'native comparisons;',len(refusals),'refusals')
