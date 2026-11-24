#!/usr/bin/env python3
"""One deletion and its canonical interior star; exact rows, reference boundaries, no extra call."""
import argparse,hashlib,json,pathlib,subprocess
R=pathlib.Path(__file__).resolve().parents[1];p=argparse.ArgumentParser();p.add_argument('--prepared',type=pathlib.Path,required=True);p.add_argument('--out',type=pathlib.Path,required=True);a=p.parse_args();F=a.prepared.resolve();O=a.out.resolve();O.mkdir(parents=True,exist_ok=False)
J=R/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar';PIN='882e180707e0e6887885853fc486fa54098620fe9a80bdcdaaa655c7e3861365';assert hashlib.sha256(J.read_bytes()).hexdigest()==PIN
EX=R/'target/debug/examples/native_deletion_dev';manifest=json.loads((F/'prepared.json').read_text());reports=[];refusals=[]
def run(cmd,env=None):return subprocess.run(list(map(str,cmd)),capture_output=True,text=True,timeout=120,env=env)
def ok(cmd,env=None):
 r=run(cmd,env);assert r.returncode==0,(cmd,r.stderr[-3000:]);return r.stdout
def rows(p):return [l for l in p.read_text().splitlines() if not l.startswith('#')]
def java(tool,d,*args):ok(['java','-XX:-UsePerfData','-Xmx512m','-jar',J,tool,'-R',d/'ref.fa',*args])
def snap():return {str(p):p.read_bytes() for p in O.rglob('*') if p.is_file()}
def reject(name,d,pa,pb,mode='joint',dest=None,expected=None):
 dest=dest or O/(name+'.vcf');before=snap();r=run([EX,mode,d/'ref.fa',pa,pb,dest],{'PATH':''});assert r.returncode==2 and snap()==before,(name,r.returncode,r.stderr);assert expected is None or expected in r.stderr,(name,r.stderr);refusals.append(dict(case=name,mode=mode,error=r.stderr.strip()))
def compare(name,d,inputs,kind):
 out=O/name;out.mkdir();results=[]
 for order in ['AB','BA']:
  m=out/(order+'.original.g.vcf');g=out/(order+'.original.vcf');rm=out/(order+'.merged.vcf');r=out/(order+'.rust.vcf')
  java('CombineGVCFs',d,'-V',inputs[order[0]],'-V',inputs[order[1]],'-O',m);java('GenotypeGVCFs',d,'-V',m,'-O',g)
  for mode,dest in [('merge',rm),('joint',r)]:
   ok([EX,mode,d/'ref.fa',inputs[order[0]],inputs[order[1]],dest],{'PATH':''});reject(name+order+'-existing-'+mode,d,inputs['A'],inputs['B'],mode,dest,'exists')
  assert rows(rm)==rows(m),(name,order,'merge',next(((x,y) for x,y in zip(rows(m),rows(rm)) if x!=y),None));assert rows(r)==rows(g),(name,order,'joint',rows(r),rows(g))
  java('GenotypeGVCFs',d,'-V',rm,'-O',out/(order+'.java-on-rust.vcf'));assert rows(out/(order+'.java-on-rust.vcf'))==rows(g)
  star=[l.split('\t') for l in rows(rm) if l.split('\t')[4]=='*,<NON_REF>'];assert len(star)==1 and star[0][1]=='452' and star[0][3]=='C' and star[0][7].startswith('DP=') and ';' not in star[0][7]
  assert len(rows(r))==1 and rows(r)[0].split('\t')[1:5]==['451','.','TC','T']
  ok([R/'upstream/csi-oracle-venv/bin/python','-c',"import pysam,sys;v=pysam.VariantFile(sys.argv[1]);assert list(v.header.samples)==['A','B'];rs=list(v);assert len(rs)==1 and rs[0].ref=='TC' and rs[0].alts==('T',);assert all(len(s['AD'])==2 and len(s['PL'])==3 for s in rs[0].samples.values())",r])
  results.append(dict(order=order,intermediate_rows=rows(rm),final_rows=rows(r)))
 reports.append(dict(case=name,kind=kind,results=results));print(name,'complete merge/final rows exact',flush=True)
for name in ['deletion_single','deletion_dual']:
 d=F/name;c=manifest[name]
 for n,h in c['hashes'].items():assert hashlib.sha256((d/n).read_bytes()).hexdigest()==h
 compare(name,d,{s:d/(s+'.g.vcf') for s in ['A','B']},'untouched original HaplotypeCaller output')
 for n,h in c['hashes'].items():assert hashlib.sha256((d/n).read_bytes()).hexdigest()==h
 reports[-1]['hashes']=c['hashes']
# Separate diagnostic reference-block boundaries, not relabeled as native producer output.
d=F/'deletion_single';seq=''.join((d/'ref.fa').read_text().splitlines()[1:]);diag=O/'diagnostic-inputs';diag.mkdir()
for name,cuts in [('anchor-start',[451]),('interior-start',[452]),('after-end',[453]),('each-base',[451,452,453])]:
 ls=[]
 for l in (d/'B.g.vcf').read_text().splitlines():
  if l.startswith('#'):ls.append(l);continue
  f=l.split('\t');start=int(f[1]);end=int(f[7][4:]) if f[7].startswith('END=') else start
  if not any(start<x<=end for x in cuts):ls.append(l);continue
  points=[start]+[x for x in cuts if start<x<=end]+[end+1]
  for lo,hi in zip(points,points[1:]):
   v=f.copy();v[1]=str(lo);v[3]=seq[lo-1];v[7]='END='+str(hi-1)
   # A real evidence change at the interior proves it is not copied from the anchor.
   if name in ['interior-start','each-base'] and lo==452:v[9]='0/0:12:36:12:0,36,540'
   ls.append('\t'.join(v))
 path=diag/(name+'.g.vcf');path.write_text('\n'.join(ls)+'\n');compare(name,d,{'A':d/'A.g.vcf','B':path},'modified reference-block diagnostic')
 if name in ['interior-start','each-base']:
  data=reports[-1]['results'][0]['intermediate_rows'];star=next(l for l in data if l.split('\t')[1]=='452');assert '\tDP=36\t' in star and star.endswith('0,36,540,36,540,540')
# Invalid sources must not be normalized into apparently valid output.
bad=O/'negative';bad.mkdir()
for name in ['two-bases','snp','insertion','star-source','phased','unknown','missing-sb','high-qd','late-corruption','duplicate','gap']:
 ls=[]
 for l in (d/'A.g.vcf').read_text().splitlines():
  if not l.startswith('#') and l.split('\t')[4]!='<NON_REF>':
   f=l.split('\t');v=f[9].split(':')
   if name=='two-bases':f[3]='TCA'
   if name=='snp':f[3]='T';f[4]='C,<NON_REF>'
   if name=='insertion':f[3]='T';f[4]='TC,<NON_REF>'
   if name=='star-source':f[4]='*,<NON_REF>'
   if name=='phased':v[0]='0|1'
   if name=='unknown':f[7]+=';Unknown=1'
   if name=='missing-sb':f[8]=':'.join(f[8].split(':')[:-1]);v=v[:-1]
   if name=='high-qd':v[3]='99';v[4]='999,0,999,1000,1000,2000'
   f[9]=':'.join(v);l='\t'.join(f)
  if name=='gap' and not l.startswith('#') and l.split('\t')[1]=='453':continue
  ls.append(l)
 if name=='late-corruption':ls.append('chr1\tbroken')
 if name=='duplicate':ls.append(next(l for l in ls if not l.startswith('#')))
 path=bad/(name+'.g.vcf');path.write_text('\n'.join(ls)+'\n')
 for mode in (['joint'] if name=='high-qd' else ['merge','joint']):reject(name,d,path,d/'B.g.vcf',mode,expected='QD >=35' if name=='high-qd' else None)
# Reference sample now has a real SNP exactly inside the deletion: never admit it.
ls=[];template=next(l.split('\t') for l in rows(d/'A.g.vcf') if l.split('\t')[4]!='<NON_REF>')
for l in (d/'B.g.vcf').read_text().splitlines():
 if l.startswith('#'):ls.append(l);continue
 f=l.split('\t');start=int(f[1]);end=int(f[7][4:]) if f[7].startswith('END=') else start
 if start<=452<=end:
  if start<452:v=f.copy();v[7]='END=451';ls.append('\t'.join(v))
  v=template.copy();v[1]='452';v[3]='C';v[4]='A,<NON_REF>';ls.append('\t'.join(v))
  if end>452:v=f.copy();v[1]='453';v[3]='A';v[7]='END='+str(end);ls.append('\t'.join(v))
 else:ls.append(l)
path=bad/'overlapping-snp.g.vcf';path.write_text('\n'.join(ls)+'\n')
for mode in ['merge','joint']:reject('overlapping-snp',d,d/'A.g.vcf',path,mode)
# Two distant valid single-base deletions must reach the one-event guard.
second=next(pos for pos in range(901,911) if seq[pos-1]!=seq[pos]);paths=[]
for sample in ['A','B']:
 ls=(d/(sample+'.g.vcf')).read_text().splitlines();ref=ls[-1].split('\t');assert ref[4]=='<NON_REF>' and ref[7]=='END=610'
 if sample=='A':
  pre=ref.copy();pre[1]='611';pre[3]=seq[610];pre[7]='END='+str(second-1);ls.append('\t'.join(pre))
  v=template.copy();v[1]=str(second);v[3]=seq[second-1:second+1];v[4]=v[3][0]+',<NON_REF>';ls.append('\t'.join(v))
  ref[1]=str(second+2);ref[3]=seq[second+1]
 else:ref[1]='611';ref[3]=seq[610]
 ref[7]='END=960';ls.append('\t'.join(ref));path=bad/('two-sites-'+sample+'.g.vcf');path.write_text('\n'.join(ls)+'\n');paths.append(path)
for mode in ['merge','joint']:reject('two-deletions',d,*paths,mode,expected='exactly one isolated deletion')
for suffix in ['.g.vcf','.vcf.gz','.gvcf','']:reject('suffix'+suffix,d,d/'A.g.vcf',d/'B.g.vcf',dest=O/('format'+suffix))
for suffix in ['.idx','.tbi','.csi']:
 dest=O/('side'+suffix+'.vcf');pathlib.Path(str(dest)+suffix).write_text('keep');reject('sidecar'+suffix,d,d/'A.g.vcf',d/'B.g.vcf',dest=dest)
(O/'verification.json').write_text(json.dumps(dict(jar_sha256=PIN,cases=reports,refusals=refusals),indent=2)+'\n');print('PASS 4 native + 8 boundary comparisons;',len(refusals),'protection checks')
