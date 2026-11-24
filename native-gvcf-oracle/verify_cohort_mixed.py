#!/usr/bin/env python3
"""Actual existing multi-site command, automatic mixed SNP routing and atomic output contract."""
import argparse,hashlib,itertools,json,pathlib,subprocess
R=pathlib.Path(__file__).resolve().parents[1];p=argparse.ArgumentParser();p.add_argument('--prepared',required=True,type=pathlib.Path);p.add_argument('--out',required=True,type=pathlib.Path);a=p.parse_args();F=a.prepared.resolve();O=a.out.resolve();O.mkdir(parents=True,exist_ok=False)
J=R/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar';PIN='882e180707e0e6887885853fc486fa54098620fe9a80bdcdaaa655c7e3861365';assert hashlib.sha256(J.read_bytes()).hexdigest()==PIN
EX=R/'target/debug/examples/native_cohort_many_dev';manifest=json.loads((F/'prepared.json').read_text());reports=[];refusals=[]
def run(cmd,env=None):return subprocess.run(list(map(str,cmd)),capture_output=True,text=True,env=env,timeout=120)
def ok(cmd,env=None):
 r=run(cmd,env);assert r.returncode==0,(cmd,r.stderr[-3000:]);return r.stdout
def rows(p):return [l for l in p.read_text().splitlines() if not l.startswith('#')]
def snap():return {str(p):p.read_bytes() for p in O.rglob('*') if p.is_file()}
def reject(name,d,inputs,mode='joint-mixed',dest=None,expected=None):
 dest=dest or O/(name+'.vcf');before=snap();r=run([EX,mode,d/'ref.fa',dest,*inputs],{'PATH':''});assert r.returncode==2 and snap()==before,(name,r.returncode,r.stderr);assert expected is None or expected in r.stderr,(name,r.stderr);refusals.append(dict(case=name,mode=mode,error=r.stderr.strip()))
def java(tool,d,*args):ok(['java','-XX:-UsePerfData','-Xmx512m','-jar',J,tool,'-R',d/'ref.fa',*args])
for name,c in manifest.items():
 d=F/name;out=O/name;out.mkdir();names=c['samples'];results=[]
 for n,h in c['hashes'].items():assert hashlib.sha256((d/n).read_bytes()).hexdigest()==h
 orders=list(itertools.permutations(names)) if len(names)==3 else [names,names[::-1],names[2:]+names[:2],names[::2]+names[1::2]]
 for order in orders:
  key=''.join(order);inputs=[d/(s+'.g.vcf') for s in order];m=out/(key+'.original.g.vcf');g=out/(key+'.original.vcf');rm=out/(key+'.merged.vcf');final=out/(key+'.joint.vcf');jg=out/(key+'.java-on-rust.vcf')
  java('CombineGVCFs',d,*[v for path in inputs for v in ['-V',path]],'-O',m);java('GenotypeGVCFs',d,'-V',m,'-O',g)
  for mode,dest in [('merge-mixed',rm),('joint-mixed',final)]:ok([EX,mode,d/'ref.fa',dest,*inputs],{'PATH':''});reject(name+key+'existing'+mode,d,inputs,mode,dest,'exists')
  assert rows(rm)==rows(m),(name,key,'merge');assert rows(final)==rows(g),(name,key,'joint',rows(final),rows(g))
  header=lambda p:next(l for l in p.read_text().splitlines() if l.startswith('#CHROM'));assert header(final)==header(g) and header(rm)==header(m)
  java('GenotypeGVCFs',d,'-V',rm,'-O',jg);assert rows(jg)==rows(g)
  variant_rows=[l.split('\t') for l in rows(rm) if l.split('\t')[4]!='<NON_REF>'];final_rows=[l.split('\t') for l in rows(final)];assert len(final_rows)==len(variant_rows)==3
  assert [int(f[1]) for f in final_rows]==[451,701,951]
  branches=[]
  for i,(before,f) in enumerate(zip(variant_rows,final_rows,strict=True)):
   actual='single' if len(before[4].split(','))==2 else 'full' if len(f[4].split(','))==2 else 'trim';branches.append(actual);assert actual==c['profiles'][i],(name,i,actual,c['profiles'])
   keys=f[8].split(':');values=[dict(zip(keys,v.split(':'))) for v in f[9:]];alts=f[4].split(',');counts=[0]*len(alts)
   for sample,v in zip(names,values,strict=True):
    gt=list(map(int,v['GT'].split('/')));assert len(v['AD'].split(','))==len(alts)+1 and len(v['PL'].split(','))==(len(alts)+1)*(len(alts)+2)//2
    if sample not in c['contributors'][i] or (actual=='trim' and sample==c['contributors'][i][1]):assert gt==[0,0]
    else:assert gt[0]==0 and gt[1]>0
    for x in gt:
     if x:counts[x-1]+=1
   info=dict(x.split('=',1) for x in f[7].split(';'));assert info['AC']==','.join(map(str,counts)) and int(info['AN'])==2*len(names)
  results.append(dict(order=key,branches=branches,intermediate_rows=rows(rm),final_rows=rows(final)))
 for n,h in c['hashes'].items():assert hashlib.sha256((d/n).read_bytes()).hexdigest()==h
 reports.append(dict(case=name,samples=names,contributors=c['contributors'],profiles=c['profiles'],hashes=c['hashes'],results=results));print(name,'all orders and branches exact',flush=True)
bad=O/'negative';bad.mkdir()
for name,c in manifest.items():
 d=F/name;names=c['samples'];inputs=[d/(s+'.g.vcf') for s in names]
 for kind in ['late-high','late-low','late-phase','late-corrupt','gap']:
  changed=inputs.copy()
  targets=c['contributors'][2] if kind=='late-low' else [c['contributors'][2][0]]
  for sample in targets:
   idx=names.index(sample);ls=[]
   for l in inputs[idx].read_text().splitlines():
    if not l.startswith('#') and l.split('\t')[1]=='951' and l.split('\t')[4]!='<NON_REF>':
     f=l.split('\t');keys=f[8].split(':');v=dict(zip(keys,f[9].split(':')))
     if kind=='late-high':v['GQ']='99';v['PL']='1999,0,1999,2000,2000,4000'
     if kind=='late-low':v['GQ']='1';v['PL']='1,0,80,90,100,120'
     if kind=='late-phase':v['GT']='0|1'
     f[9]=':'.join(v[k] for k in keys);l='\t'.join(f)
    ls.append(l)
   if kind=='late-corrupt':ls.append('chr1\tbroken')
   if kind=='gap':ls.remove(next(l for l in ls if not l.startswith('#')))
   path=bad/(name+kind+sample+'.g.vcf');path.write_text('\n'.join(ls)+'\n');changed[idx]=path
  reject(name+kind,d,changed,expected='QD >=35' if kind=='late-high' else 'mixed cohort low-confidence' if kind=='late-low' else None)
 # A third donor at the LAST site must refuse the entire request.
 donor=c['contributors'][2][0];ref=next(n for n in names if n not in c['contributors'][2]);path=bad/(name+'third.g.vcf');path.write_text('\n'.join(l.rsplit('\t',1)[0]+'\t'+ref if l.startswith('#CHROM') else l for l in (d/(donor+'.g.vcf')).read_text().splitlines())+'\n');changed=inputs.copy();changed[names.index(ref)]=path;reject(name+'third',d,changed)
 reject(name+'legacy',d,inputs,mode='joint',expected='different ALT');reject(name+'duplicate',d,[*inputs[:-1],inputs[0]])
 for suffix in ['.g.vcf','.gvcf','.vcf.gz','']:reject(name+suffix,d,inputs,dest=O/(name+'bad'+suffix))
 for side in ['.idx','.tbi','.csi']:
  dest=O/(name+side+'.vcf');pathlib.Path(str(dest)+side).write_text('keep');reject(name+side,d,inputs,dest=dest)
 reject(name+'missing-dir',d,inputs,dest=O/'missing'/'result.vcf');reject(name+'unknown',d,inputs,mode='auto')
d=F/'five_mixed';inputs=[d/(s+'.g.vcf') for s in 'ABCDE'];reject('two',d,inputs[:2]);reject('six',d,inputs+[inputs[0]])
(O/'verification.json').write_text(json.dumps(dict(jar_sha256=PIN,cases=reports,refusals=refusals,scope='existing command explicit mixed mode, three separated sites, three/four/five samples, bounded single/full/trim paths'),indent=2)+'\n');print('PASS',sum(len(c['results']) for c in reports),'native comparisons;',len(refusals),'protections')
