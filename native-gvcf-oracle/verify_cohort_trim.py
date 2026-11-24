#!/usr/bin/env python3
"""Unmodified producer evidence and explicit profile boundaries for cohort ALT trimming."""
import argparse,hashlib,json,pathlib,subprocess
R=pathlib.Path(__file__).resolve().parents[1];p=argparse.ArgumentParser();p.add_argument('--prepared',required=True,type=pathlib.Path);p.add_argument('--extra-prepared',type=pathlib.Path);p.add_argument('--out',required=True,type=pathlib.Path);a=p.parse_args();O=a.out.resolve();O.mkdir(parents=True,exist_ok=False)
J=R/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar';PIN='882e180707e0e6887885853fc486fa54098620fe9a80bdcdaaa655c7e3861365';assert hashlib.sha256(J.read_bytes()).hexdigest()==PIN
EX=R/'target/debug/examples/native_cohort_trim_joint_dev';FULL=R/'target/debug/examples/native_cohort_distinct_joint_dev';MERGE=R/'target/debug/examples/native_cohort_distinct_merge_dev'
catalog={}
for root in [a.prepared,a.extra_prepared]:
 if root:
  for name,c in json.loads((root/'prepared.json').read_text()).items():assert name not in catalog;catalog[name]=(root.resolve()/name,c)
reports=[];refusals=[]
def run(cmd,env=None):return subprocess.run(list(map(str,cmd)),capture_output=True,text=True,env=env,timeout=120)
def ok(cmd,env=None):
 r=run(cmd,env);assert r.returncode==0,(cmd,r.stderr[-3000:]);return r.stdout
def rows(p):return [l for l in p.read_text().splitlines() if not l.startswith('#')]
def snap():return {str(p):p.read_bytes() for p in O.rglob('*') if p.is_file()}
def reject(name,d,inputs,exe=EX,dest=None,mode='joint',expected=None):
 dest=dest or O/(name+'.vcf');before=snap();r=run([exe,mode,d/'ref.fa',dest,*inputs],{'PATH':''});assert r.returncode==2 and snap()==before,(name,r.returncode,r.stderr);assert expected is None or expected in r.stderr,(name,r.stderr);refusals.append(dict(case=name,error=r.stderr.strip()))
def java(tool,d,*args):ok(['java','-XX:-UsePerfData','-Xmx512m','-jar',J,tool,'-R',d/'ref.fa',*args])
for name,(d,c) in catalog.items():
 names=c['samples'];out=O/name;out.mkdir();results=[]
 for n,h in c['hashes'].items():assert hashlib.sha256((d/n).read_bytes()).hexdigest()==h
 for order in [names,names[::-1]]:
  key=''.join(order);inputs=[d/(s+'.g.vcf') for s in order];m=out/(key+'.original.g.vcf');g=out/(key+'.original.vcf');rm=out/(key+'.merged.vcf');final=out/(key+'.joint.vcf');jg=out/(key+'.java-on-rust.vcf')
  java('CombineGVCFs',d,*[v for path in inputs for v in ['-V',path]],'-O',m);java('GenotypeGVCFs',d,'-V',m,'-O',g)
  ok([MERGE,'merge',d/'ref.fa',rm,*inputs],{'PATH':''});assert rows(rm)==rows(m),(name,key,'merge')
  mr=next(l.split('\t') for l in rows(m) if l.split('\t')[4]!='<NON_REF>');assert set(mr[4].split(','))=={'A','G','<NON_REF>'}
  gr=rows(g);assert len(gr)==1;f=gr[0].split('\t');trim=',' not in f[4];chosen=EX if trim else FULL
  ok([chosen,'joint',d/'ref.fa',final,*inputs],{'PATH':''});assert rows(final)==gr,(name,key,rows(final),gr)
  reject(name+key+'existing',d,inputs,exe=chosen,dest=final,expected='exists')
  reject(name+key+'wrong-profile',d,inputs,exe=FULL if trim else EX,expected='retention' if trim else 'exactly one')
  java('GenotypeGVCFs',d,'-V',rm,'-O',jg);assert rows(jg)==gr
  header=lambda p:next(l for l in p.read_text().splitlines() if l.startswith('#CHROM'));assert header(final)==header(g) and header(rm)==header(m)
  if trim:
   assert f[4]=='A';keys=f[8].split(':');v=[dict(zip(keys,col.split(':'))) for col in f[9:]]
   assert [x['GT'] for x in v]==['0/1' if sample==c['contributors'][0] else '0/0' for sample in names]
   assert all(len(x['AD'].split(','))==2 and len(x['PL'].split(','))==3 for x in v)
   weak=v[names.index(c['contributors'][1])];assert int(weak['DP'])>sum(map(int,weak['AD'].split(','))) # retained DP is not replaced by trimmed AD sum
  results.append(dict(order=key,trimmed=trim,retained_source_index=mr[4].split(',').index(f[4])+1 if trim else None,intermediate_rows=rows(rm),final_rows=gr))
 for n,h in c['hashes'].items():assert hashlib.sha256((d/n).read_bytes()).hexdigest()==h
 reports.append(dict(case=name,samples=names,contributors=c['contributors'],hashes=c['hashes'],results=results));print(name,'two orders full rows exact; trimmed=',trim,flush=True)
# Deliberately edited negative copies, separate from untouched native positive inputs.
bad=O/'negative';bad.mkdir()
for prefix in ['three','four','five']:
 name=prefix+'_trim_q20';d,c=catalog[name];names=c['samples'];inputs=[d/(s+'.g.vcf') for s in names]
 idx=names.index(c['contributors'][0])
 for kind in ['low','high','phase','bad-pl','indel','late-corrupt','gap']:
  ls=[]
  for l in inputs[idx].read_text().splitlines():
   if not l.startswith('#') and l.split('\t')[4]!='<NON_REF>':
    f=l.split('\t');keys=f[8].split(':');v=dict(zip(keys,f[9].split(':')))
    if kind=='low':v['GQ']='1';v['PL']='1,0,80,90,100,120'
    if kind=='high':v['GQ']='99';v['PL']='1999,0,1999,2000,2000,4000'
    if kind=='phase':v['GT']='0|1'
    if kind=='bad-pl':v['PL']='0,0,0'
    if kind=='indel':f[4]=f[3]+'A,<NON_REF>'
    f[9]=':'.join(v[k] for k in keys);l='\t'.join(f)
   ls.append(l)
  if kind=='late-corrupt':ls.append('chr1\tbroken')
  if kind=='gap':ls.remove(next(l for l in ls if not l.startswith('#')))
  path=bad/(name+kind+'.g.vcf');path.write_text('\n'.join(ls)+'\n');changed=inputs.copy();changed[idx]=path;reject(name+kind,d,changed)
 reject(name+'duplicate',d,[*inputs[:-1],inputs[0]])
 for suffix in ['.g.vcf','.gvcf','.vcf.gz','']:reject(name+suffix,d,inputs,dest=O/(name+'bad'+suffix))
 for side in ['.idx','.tbi','.csi']:
  dest=O/(name+side+'.vcf');pathlib.Path(str(dest)+side).write_text('keep');reject(name+side,d,inputs,dest=dest)
 reject(name+'missing-dir',d,inputs,dest=O/'missing'/'out.vcf');reject(name+'unknown-mode',d,inputs,mode='auto')
d,c=catalog['five_trim_q20'];inputs=[d/(s+'.g.vcf') for s in c['samples']];reject('two-samples',d,inputs[:2]);reject('six-samples',d,inputs+[inputs[0]])
(O/'verification.json').write_text(json.dumps(dict(jar_sha256=PIN,cases=reports,refusals=refusals,scope='native three/four/five sample SNP, two distinct donors, one retained ALT; full-retention inputs are counterexamples for new entry'),indent=2)+'\n');print('PASS',sum(len(c['results']) for c in reports),'native comparisons;',len(refusals),'protections')
