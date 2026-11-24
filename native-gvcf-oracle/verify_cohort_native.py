#!/usr/bin/env python3
"""Actual four/five-sample bounded command; native unmodified producer files, full oracle rows."""
import argparse,hashlib,json,pathlib,subprocess
R=pathlib.Path(__file__).resolve().parents[1];p=argparse.ArgumentParser();p.add_argument('--prepared',required=True,type=pathlib.Path);p.add_argument('--out',required=True,type=pathlib.Path);a=p.parse_args();F=a.prepared.resolve();O=a.out.resolve();O.mkdir(parents=True,exist_ok=False)
J=R/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar';PIN='882e180707e0e6887885853fc486fa54098620fe9a80bdcdaaa655c7e3861365';assert hashlib.sha256(J.read_bytes()).hexdigest()==PIN
EX=R/'target/debug/examples/native_cohort_dev';manifest=json.loads((F/'prepared.json').read_text());reports=[];refusals=[]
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
 orders=[names,names[::-1],names[2:]+names[:2],names[::2]+names[1::2]];assert len({tuple(x) for x in orders})==4
 for order in orders:
  key=''.join(order);inputs=[d/(s+'.g.vcf') for s in order];m=out/(key+'.original.g.vcf');g=out/(key+'.original.vcf');rm=out/(key+'.merged.vcf');final=out/(key+'.joint.vcf');jg=out/(key+'.java-on-rust.vcf')
  java('CombineGVCFs',d,*[v for path in inputs for v in ['-V',path]],'-O',m);java('GenotypeGVCFs',d,'-V',m,'-O',g)
  for mode,dest in [('merge',rm),('joint',final)]:ok([EX,mode,d/'ref.fa',dest,*inputs],{'PATH':''});reject(name+key+'-existing-'+mode,d,inputs,mode,dest,'exists')
  assert rows(rm)==rows(m),(name,key,'merge');assert rows(final)==rows(g),(name,key,'joint',rows(final),rows(g))
  header=lambda p:next(l for l in p.read_text().splitlines() if l.startswith('#CHROM'));assert header(final)==header(g) and header(rm)==header(m)
  java('GenotypeGVCFs',d,'-V',rm,'-O',jg);assert rows(jg)==rows(g)
  ok([R/'upstream/csi-oracle-venv/bin/python','-c',"import pysam,sys;v=pysam.VariantFile(sys.argv[1]);names=list(sys.argv[2]);assert list(v.header.samples)==names;rs=list(v);assert len(rs)==1;site=rs[0];assert site.info['AN']==2*len(names);\nfor s in site.samples.values():\n assert len(s['PL'])==3 and len(s['AD'])==2",final,''.join(names)])
  results.append(dict(order=key,intermediate_rows=rows(rm),final_rows=rows(final)))
 for n,h in c['hashes'].items():assert hashlib.sha256((d/n).read_bytes()).hexdigest()==h
 reports.append(dict(case=name,samples=names,contributors=c['contributors'],hashes=c['hashes'],results=results));print(name,'four orders complete rows exact',flush=True)
# Negative copies are distinct from native producer evidence.
bad=O/'negative';bad.mkdir();d=F/'four_single';inputs=[d/(s+'.g.vcf') for s in 'ABCD']
for name in ['low','high','phased','indel','missing-sb','bad-pl']:
 ls=[]
 for l in inputs[0].read_text().splitlines():
  if not l.startswith('#') and l.split('\t')[4]!='<NON_REF>':
   f=l.split('\t');v=f[9].split(':')
   if name=='low':v[3]='1';v[4]='1,0,80,90,100,120'
   if name=='high':v[3]='99';v[4]='1999,0,1999,2000,2000,4000'
   if name=='phased':v[0]='0|1'
   if name=='indel':f[4]='TA,<NON_REF>'
   if name=='missing-sb':v=v[:-1];f[8]=':'.join(f[8].split(':')[:-1])
   if name=='bad-pl':v[4]='0,0,0'
   f[9]=':'.join(v);l='\t'.join(f)
  ls.append(l)
 path=bad/(name+'.g.vcf');path.write_text('\n'.join(ls)+'\n');reject(name,d,[path,*inputs[1:]],expected='low-confidence' if name=='low' else 'QD >=35' if name=='high' else None)
for n in [4,5]:
 d=F/('four_dual' if n==4 else 'five_dual');names=list('ABCDE'[:n]);inputs=[d/(s+'.g.vcf') for s in names]
 for name in ['late-corrupt','gap','wrong-end']:
  ls=inputs[-1].read_text().splitlines()
  if name=='late-corrupt':ls.append('chr1\tbroken')
  if name=='gap':first=next(l for l in ls if not l.startswith('#'));ls.remove(first)
  if name=='wrong-end':ls[-1]=ls[-1].replace('END=610','END=609')
  path=bad/(str(n)+name+'.g.vcf');path.write_text('\n'.join(ls)+'\n');reject(str(n)+name,d,[*inputs[:-1],path])
 # The sample D is a genuine native heterozygous contributor in both families.
 ls=[]
 for l in (d/'D.g.vcf').read_text().splitlines():
  if not l.startswith('#') and l.split('\t')[4]!='<NON_REF>':f=l.split('\t');f[4]='G,<NON_REF>';l='\t'.join(f)
  ls.append(l)
 path=bad/(str(n)+'different-alt.g.vcf');path.write_text('\n'.join(ls)+'\n');changed=inputs.copy();changed[3]=path;reject(str(n)+'different-alt',d,changed,expected='different ALT')
 # Third concrete contributor is unverified even though one/two reference samples remain.
 ls=(d/'D.g.vcf').read_text().splitlines();path=bad/(str(n)+'third-contributor.g.vcf');path.write_text('\n'.join(l[:-1]+'C' if l.startswith('#CHROM') else l for l in ls)+'\n');changed=inputs.copy();changed[2]=path;reject(str(n)+'third-contributor',d,changed,expected='at most two contributors')
 reject(str(n)+'duplicate',d,[*inputs[:-1],inputs[0]])
 for suffix in ['.g.vcf','.gvcf','.vcf.gz','']:reject(str(n)+'suffix'+suffix,d,inputs,dest=O/(str(n)+'bad'+suffix))
 for side in ['.idx','.tbi','.csi']:
  dest=O/(str(n)+side+'.vcf');pathlib.Path(str(dest)+side).write_text('keep');reject(str(n)+side,d,inputs,dest=dest)
 reject(str(n)+'missing-parent',d,inputs,dest=O/'missing'/str(n)/'result.vcf')
d=F/'five_single';inputs=[d/(s+'.g.vcf') for s in 'ABCDE'];reject('three-samples',d,inputs[:3]);reject('six-samples',d,inputs+[inputs[0]]);reject('unknown-mode',d,inputs,mode='auto')
(O/'verification.json').write_text(json.dumps(dict(jar_sha256=PIN,cases=reports,refusals=refusals,scope='four/five samples, one biallelic SNP, at most two heterozygous contributors; sampled order permutations'),indent=2)+'\n');print('PASS 16 native comparisons;',len(refusals),'protections')
