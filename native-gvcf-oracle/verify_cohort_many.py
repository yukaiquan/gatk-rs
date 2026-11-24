#!/usr/bin/env python3
"""Actual three-to-five-sample three-SNP command; native unmodified producer files, full oracle rows."""
import argparse,hashlib,json,pathlib,subprocess
R=pathlib.Path(__file__).resolve().parents[1];p=argparse.ArgumentParser();p.add_argument('--prepared',required=True,type=pathlib.Path);p.add_argument('--out',required=True,type=pathlib.Path);a=p.parse_args();F=a.prepared.resolve();O=a.out.resolve();O.mkdir(parents=True,exist_ok=False)
J=R/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar';PIN='882e180707e0e6887885853fc486fa54098620fe9a80bdcdaaa655c7e3861365';assert hashlib.sha256(J.read_bytes()).hexdigest()==PIN
EX=R/'target/debug/examples/native_cohort_many_dev';manifest=json.loads((F/'prepared.json').read_text());reports=[];refusals=[]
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
 orders=[names,names[::-1]]
 for order in orders:
  key=''.join(order);inputs=[d/(s+'.g.vcf') for s in order];m=out/(key+'.original.g.vcf');g=out/(key+'.original.vcf');rm=out/(key+'.merged.vcf');final=out/(key+'.joint.vcf');jg=out/(key+'.java-on-rust.vcf')
  java('CombineGVCFs',d,*[v for path in inputs for v in ['-V',path]],'-O',m);java('GenotypeGVCFs',d,'-V',m,'-O',g)
  for mode,dest in [('merge',rm),('joint',final)]:ok([EX,mode,d/'ref.fa',dest,*inputs],{'PATH':''});reject(name+key+'-existing-'+mode,d,inputs,mode,dest,'exists')
  assert rows(rm)==rows(m),(name,key,'merge');assert rows(final)==rows(g),(name,key,'joint',rows(final),rows(g))
  header=lambda p:next(l for l in p.read_text().splitlines() if l.startswith('#CHROM'));assert header(final)==header(g) and header(rm)==header(m)
  java('GenotypeGVCFs',d,'-V',rm,'-O',jg);assert rows(jg)==rows(g)
  ok([R/'upstream/csi-oracle-venv/bin/python','-c',"import pysam,sys;v=pysam.VariantFile(sys.argv[1]);names=list(sys.argv[2]);assert list(v.header.samples)==names;rs=list(v);assert len(rs)==3;assert all(site.info['AN']==2*len(names) for site in rs);\nfor site in rs:\n for s in site.samples.values():\n  assert len(s['PL'])==3 and len(s['AD'])==2",final,''.join(names)])
  for row,contributors in zip(rows(final),c['contributors'],strict=True):
   f=row.split('\t');gt=f[8].split(':').index('GT');assert [x.split(':')[gt] for x in f[9:]]==['0/1' if n in contributors else '0/0' for n in names],(name,row,contributors)
  results.append(dict(order=key,intermediate_rows=rows(rm),final_rows=rows(final)))
 for n,h in c['hashes'].items():assert hashlib.sha256((d/n).read_bytes()).hexdigest()==h
 reports.append(dict(case=name,samples=names,contributors=c['contributors'],hashes=c['hashes'],results=results));print(name,'two orders, three sites complete rows exact',flush=True)
# Deliberately modified negative files are NOT native-producer positive evidence.
bad=O/'negative';bad.mkdir()
for name,c in manifest.items():
 d=F/name;names=c['samples'];inputs=[d/(s+'.g.vcf') for s in names]
 # Last site's contributor: earlier sites can succeed but no partial output is allowed.
 idx=names.index(c['contributors'][-1][0]);source=inputs[idx]
 for kind in ['low','high','different-alt','phased','bad-pl','late-corrupt','gap']:
  ls=source.read_text().splitlines();last=max(int(l.split('\t')[1]) for l in ls if not l.startswith('#') and l.split('\t')[4]!='<NON_REF>')
  changed=[]
  for l in ls:
   if not l.startswith('#') and int(l.split('\t')[1])==last and l.split('\t')[4]!='<NON_REF>':
    f=l.split('\t');keys=f[8].split(':');v=dict(zip(keys,f[9].split(':')))
    if kind=='low':v['GQ']='1';v['PL']='1,0,80,90,100,120'
    if kind=='high':v['GQ']='99';v['PL']='1999,0,1999,2000,2000,4000'
    if kind=='different-alt':f[4]=next(b for b in 'ACGT' if b!=f[3] and b!=f[4].split(',')[0])+',<NON_REF>'
    if kind=='phased':v['GT']='0|1'
    if kind=='bad-pl':v['PL']='0,0,0'
    f[9]=':'.join(v[k] for k in keys);l='\t'.join(f)
   changed.append(l)
  if kind=='late-corrupt':changed.append('chr1\tbroken')
  if kind=='gap':changed.remove(next(l for l in changed if not l.startswith('#')))
  path=bad/(name+kind+'.g.vcf');path.write_text('\n'.join(changed)+'\n');args=inputs.copy();args[idx]=path
  # Altering a lone contributor's ALT is still a valid same-ALT SNP; use a second contributor below.
  if kind=='different-alt' and len(c['contributors'][-1])==1:continue
  if kind=='low' and len(c['contributors'][-1])>1:continue
  reject(name+kind,d,args,expected='low-confidence' if kind=='low' and len(c['contributors'][-1])==1 else None)
 # Duplicate names, resource count, output format and atomic publication contract.
 reject(name+'duplicate',d,[*inputs[:-1],inputs[0]])
 reject(name+'unknown',d,inputs,mode='auto')
 for suffix in ['.g.vcf','.gvcf','.vcf.gz','']:reject(name+'suffix'+suffix,d,inputs,dest=O/(name+'bad'+suffix))
 for side in ['.idx','.tbi','.csi']:
  dest=O/(name+side+'.vcf');pathlib.Path(str(dest)+side).write_text('keep');reject(name+side,d,inputs,dest=dest)
 reject(name+'missing-parent',d,inputs,dest=O/'missing'/name/'result.vcf')
# All three tracks may contribute somewhere, but three at ONE site remain unsupported.
d=F/'three_many';inputs=[d/(s+'.g.vcf') for s in 'ABC'];path=bad/'third-contributor.g.vcf'
path.write_text('\n'.join(l[:-1]+'C' if l.startswith('#CHROM') else l for l in inputs[0].read_text().splitlines())+'\n')
reject('third-contributor-one-site',d,[*inputs[:2],path],expected='one or two contributors')
# Both final-site donors must be weak for the five-sample low-confidence counterexample.
d=F/'five_many';inputs=[d/(s+'.g.vcf') for s in 'ABCDE']
for sample in ['B','C']:
 ls=[]
 for l in (d/(sample+'.g.vcf')).read_text().splitlines():
  if not l.startswith('#') and l.split('\t')[1]=='951' and l.split('\t')[4]!='<NON_REF>':
   f=l.split('\t');keys=f[8].split(':');v=dict(zip(keys,f[9].split(':')));v['GQ']='1';v['PL']='1,0,80,90,100,120';f[9]=':'.join(v[k] for k in keys);l='\t'.join(f)
  ls.append(l)
 path=bad/('weak-'+sample+'.g.vcf');path.write_text('\n'.join(ls)+'\n');inputs['ABCDE'.index(sample)]=path
reject('last-site-both-weak',d,inputs,expected='low-confidence')
# Existing one-site cohorts cannot silently enter this three-site profile.
single=R/'tests/work/cohort-native/five_single';reject('single-site',single,[single/(s+'.g.vcf') for s in 'ABCDE'],expected='exactly three')
d=F/'five_many';inputs=[d/(s+'.g.vcf') for s in 'ABCDE'];reject('two-samples',d,inputs[:2]);reject('six-samples',d,inputs+[inputs[0]])
(O/'verification.json').write_text(json.dumps(dict(jar_sha256=PIN,cases=reports,refusals=refusals,scope='three/four/five samples, exactly three separated biallelic SNPs, one/two contributors per site; two input orders'),indent=2)+'\n')
print('PASS',len(reports)*2,'native comparisons;',len(refusals),'protections')
