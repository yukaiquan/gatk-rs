#!/usr/bin/env python3
"""Actual existing mixed command across one to five bounded sites and resource/refusal boundaries."""
import argparse,hashlib,json,pathlib,subprocess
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
 if name.endswith(('_six','_zero')):continue
 d=F/name;out=O/name;out.mkdir();names=c['samples'];results=[]
 for n,h in c['hashes'].items():assert hashlib.sha256((d/n).read_bytes()).hexdigest()==h
 orders=[names,names[::-1]]
 for order in orders:
  key=''.join(order);inputs=[d/(s+'.g.vcf') for s in order];m=out/(key+'.original.g.vcf');g=out/(key+'.original.vcf');rm=out/(key+'.merged.vcf');final=out/(key+'.joint.vcf');jg=out/(key+'.java-on-rust.vcf')
  java('CombineGVCFs',d,*[v for path in inputs for v in ['-V',path]],'-O',m);java('GenotypeGVCFs',d,'-V',m,'-O',g)
  for mode,dest in [('merge-mixed',rm),('joint-mixed',final)]:ok([EX,mode,d/'ref.fa',dest,*inputs],{'PATH':''});reject(name+key+'existing'+mode,d,inputs,mode,dest,'exists')
  assert rows(rm)==rows(m),(name,key,'merge');assert rows(final)==rows(g),(name,key,'joint',rows(final),rows(g))
  header=lambda p:next(l for l in p.read_text().splitlines() if l.startswith('#CHROM'));assert header(final)==header(g) and header(rm)==header(m)
  java('GenotypeGVCFs',d,'-V',rm,'-O',jg);assert rows(jg)==rows(g)
  variant_rows=[l.split('\t') for l in rows(rm) if l.split('\t')[4]!='<NON_REF>'];final_rows=[l.split('\t') for l in rows(final)];assert len(final_rows)==len(variant_rows)==len(c['profiles'])
  assert [int(f[1]) for f in final_rows]==[451+250*k for k in range(len(c['profiles']))]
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
 if name.endswith(('_six','_zero')):
  for order in [inputs,inputs[::-1]]:
   for mode in ['joint-mixed','merge-mixed']:reject(name+mode+order[0].stem,d,order,mode=mode,expected='one to five')
  continue
 reject(name+'old-mode',d,inputs,mode='joint') # old mode still requires exactly three sites
 if len(c['profiles'])<4:continue
 last=len(c['profiles'])-1;position=str(451+250*last)
 for kind in ['late-high','late-low','late-corrupt']:
  changed=inputs.copy();targets=c['contributors'][last] if kind=='late-low' else [c['contributors'][last][0]]
  for sample in targets:
   idx=names.index(sample);ls=[]
   for l in inputs[idx].read_text().splitlines():
    if not l.startswith('#') and l.split('\t')[1]==position and l.split('\t')[4]!='<NON_REF>':
     f=l.split('\t');keys=f[8].split(':');v=dict(zip(keys,f[9].split(':')))
     if kind=='late-high':v['GQ']='99';v['PL']='1999,0,1999,2000,2000,4000'
     if kind=='late-low':v['GQ']='1';v['PL']='1,0,80,90,100,120'
     f[9]=':'.join(v[k] for k in keys);l='\t'.join(f)
    ls.append(l)
   if kind=='late-corrupt':ls.append('chr1\tbroken')
   path=bad/(name+kind+sample+'.g.vcf');path.write_text('\n'.join(ls)+'\n');changed[idx]=path
  reject(name+kind,d,changed,expected='QD >=35' if kind=='late-high' else None)
  sentinel=O/(name+kind+'existing.vcf');sentinel.write_text('previous user output\n');reject(name+kind+'keep-old',d,changed,dest=sentinel)
 reject(name+'duplicate',d,[*inputs[:-1],inputs[0]])
 for suffix in ['.g.vcf','.vcf.gz','']:reject(name+suffix,d,inputs,dest=O/(name+'bad'+suffix))
 for side in ['.idx','.tbi','.csi']:
  dest=O/(name+side+'.vcf');pathlib.Path(str(dest)+side).write_text('keep');reject(name+side,d,inputs,dest=dest)
 reject(name+'missing-dir',d,inputs,dest=O/'missing'/'result.vcf')
d=F/'five_5';inputs=[d/(s+'.g.vcf') for s in 'ABCDE'];reject('two-samples',d,inputs[:2]);reject('six-samples',d,inputs+[inputs[0]])
large=bad/'oversize.g.vcf';large.write_bytes(b'x'*(1024*1024+1));reject('file-byte-cap',d,[*inputs[:-1],large],expected='input exceeds 1 MiB')
large_ref=bad/'reference';large_ref.mkdir();(large_ref/'ref.fa').write_text('>chr1\n'+'A'*4097+'\n');reject('reference-base-cap',large_ref,inputs,expected='bounded ACGT reference')
(O/'verification.json').write_text(json.dumps(dict(jar_sha256=PIN,cases=reports,refusals=refusals,scope='one/two/four/five separated sites, three/four/five samples; repeated single/full/trim routes; zero/six source events rejected'),indent=2)+'\n');print('PASS',sum(len(c['results']) for c in reports),'native comparisons;',len(refusals),'protections')
