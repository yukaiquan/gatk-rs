#!/usr/bin/env python3
"""Actual four/five-sample bounded command; native unmodified producer files, full oracle rows."""
import argparse,hashlib,itertools,json,pathlib,subprocess
R=pathlib.Path(__file__).resolve().parents[1];p=argparse.ArgumentParser();p.add_argument('--prepared',required=True,type=pathlib.Path);p.add_argument('--out',required=True,type=pathlib.Path);a=p.parse_args();F=a.prepared.resolve();O=a.out.resolve();O.mkdir(parents=True,exist_ok=False)
J=R/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar';PIN='882e180707e0e6887885853fc486fa54098620fe9a80bdcdaaa655c7e3861365';assert hashlib.sha256(J.read_bytes()).hexdigest()==PIN
MERGE=R/'target/debug/examples/native_cohort_distinct_merge_dev';EX=R/'target/debug/examples/native_cohort_distinct_joint_dev';manifest=json.loads((F/'prepared.json').read_text());reports=[];refusals=[]
def run(cmd,env=None):return subprocess.run(list(map(str,cmd)),capture_output=True,text=True,env=env,timeout=120)
def ok(cmd,env=None):
 r=run(cmd,env);assert r.returncode==0,(cmd,r.stderr[-3000:]);return r.stdout
def rows(p):return [l for l in p.read_text().splitlines() if not l.startswith('#')]
def snap():return {str(p):p.read_bytes() for p in O.rglob('*') if p.is_file()}
def reject(name,d,inputs,mode='joint',dest=None,expected=None):
 dest=dest or O/(name+'.vcf');before=snap();r=run([EX,mode,d/'ref.fa',dest,*inputs],{'PATH':''});assert r.returncode==2 and snap()==before,(name,r.returncode,r.stderr);assert expected is None or expected in r.stderr,(name,r.stderr);refusals.append(dict(case=name,mode=mode,error=r.stderr.strip()))
def java(tool,d,*args):ok(['java','-XX:-UsePerfData','-Xmx512m','-jar',J,tool,'-R',d/'ref.fa',*args])
for name,c in manifest.items():
 d=F/name;out=O/name;out.mkdir();names=c['samples'];results=[]
 for n,h in c['hashes'].items():assert hashlib.sha256((d/n).read_bytes()).hexdigest()==h
 orders=list(itertools.permutations(names)) if len(names)==3 else [names,names[::-1],names[2:]+names[:2],names[::2]+names[1::2]]
 for order in orders:
  key=''.join(order);inputs=[d/(s+'.g.vcf') for s in order];m=out/(key+'.original.g.vcf');g=out/(key+'.original.vcf');rm=out/(key+'.merged.vcf');final=out/(key+'.joint.vcf');jg=out/(key+'.java-on-rust.vcf')
  java('CombineGVCFs',d,*[v for path in inputs for v in ['-V',path]],'-O',m);java('GenotypeGVCFs',d,'-V',m,'-O',g)
  ok([MERGE,'merge',d/'ref.fa',rm,*inputs],{'PATH':''})
  ok([EX,'joint',d/'ref.fa',final,*inputs],{'PATH':''});reject(name+key+'-existing',d,inputs,'joint',final,'exists')
  assert rows(final)==rows(g),(name,key,'joint',rows(final),rows(g))
  assert rows(rm)==rows(m),(name,key,'merge')
  header=lambda p:next(l for l in p.read_text().splitlines() if l.startswith('#CHROM'));assert header(rm)==header(m) and header(final)==header(g)
  java('GenotypeGVCFs',d,'-V',rm,'-O',jg);assert rows(jg)==rows(g)
  # Independent Number=R/G and reference-sample projection check.
  row=next(l for l in rows(rm) if l.split('\t')[4]!='<NON_REF>');f=row.split('\t');als=f[4].split(',');assert set(als)=={'A','G','<NON_REF>'} and als[-1]=='<NON_REF>';keys=f[8].split(':')
  for sample,col in zip(names,f[9:],strict=True):
   v=dict(zip(keys,col.split(':')));assert len(v['PL'].split(','))==10
   if sample in c['contributors']:assert len(v['AD'].split(','))==4 and len(v['SB'].split(','))==4
   else:assert v['AD']=='.' and ('SB' not in v or v['SB']=='.')
  results.append(dict(order=key,intermediate_rows=rows(rm),original_downstream_rows=rows(jg),rust_final_rows=rows(final)))
 for n,h in c['hashes'].items():assert hashlib.sha256((d/n).read_bytes()).hexdigest()==h
 reports.append(dict(case=name,samples=names,contributors=c['contributors'],hashes=c['hashes'],results=results));print(name,'selected orders complete merge/downstream rows exact',flush=True)
# Joint entry keeps unsupported confidence/shape branches closed.
bad=O/'negative';bad.mkdir()
for name,c in manifest.items():
 d=F/name;names=c['samples'];inputs=[d/(s+'.g.vcf') for s in names]
 reject(name+'merge-closed',d,inputs,mode='merge');reject(name+'duplicate',d,[*inputs[:-1],inputs[0]])
 donor=c['contributors'][1];idx=names.index(donor)
 for kind in ['same-alt','indel','bad-pl','missing-sb','phase','late-corrupt','gap','low','high']:
  ls=[]
  for l in inputs[idx].read_text().splitlines():
   if not l.startswith('#') and l.split('\t')[4]!='<NON_REF>':
    f=l.split('\t');keys=f[8].split(':');v=dict(zip(keys,f[9].split(':')))
    if kind=='same-alt':f[4]='A,<NON_REF>'
    if kind=='indel':f[4]=f[3]+'A,<NON_REF>'
    if kind=='bad-pl':v['PL']='0,0,0'
    if kind=='low':v['GQ']='1';v['PL']='1,0,80,90,100,120'
    if kind=='high':v['GQ']='99';v['PL']='1999,0,1999,2000,2000,4000'
    if kind=='missing-sb':keys.remove('SB')
    if kind=='phase':v['GT']='0|1'
    f[8]=':'.join(keys);f[9]=':'.join(v[k] for k in keys);l='\t'.join(f)
   ls.append(l)
  if kind=='late-corrupt':ls.append('chr1\tbroken')
  if kind=='gap':ls.remove(next(l for l in ls if not l.startswith('#')))
  path=bad/(name+kind+'.g.vcf');path.write_text('\n'.join(ls)+'\n');changed=inputs.copy();changed[idx]=path;reject(name+kind,d,changed)
 # Third contributor must remain rejected, even if only two distinct bases occur.
 ref=next(n for n in names if n not in c['contributors']);path=bad/(name+'third.g.vcf');path.write_text('\n'.join(l.rsplit('\t',1)[0]+'\t'+ref if l.startswith('#CHROM') else l for l in inputs[idx].read_text().splitlines())+'\n');changed=inputs.copy();changed[names.index(ref)]=path;reject(name+'third',d,changed)
 for side in ['.idx','.tbi','.csi']:
  dest=O/(name+side+'.vcf');pathlib.Path(str(dest)+side).write_text('keep');reject(name+side,d,inputs,dest=dest)
 for suffix in ['.g.vcf','.gvcf','.vcf.gz','']:reject(name+'suffix'+suffix,d,inputs,dest=O/(name+'bad'+suffix))
 reject(name+'missing-dir',d,inputs,dest=O/'missing'/'out.vcf')
d=F/'five_distinct';inputs=[d/(s+'.g.vcf') for s in 'ABCDE'];reject('two',d,inputs[:2]);reject('six',d,inputs+[inputs[0]])
(O/'verification.json').write_text(json.dumps(dict(jar_sha256=PIN,cases=reports,refusals=refusals,scope='confident full-retention pure Rust joint, three/four/five samples, two distinct-ALT contributors, remaining reference-only; selected permutations'),indent=2)+'\n');print('PASS',sum(len(c['results']) for c in reports),'complete final/native comparisons;',len(refusals),'protections')
