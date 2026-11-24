#!/usr/bin/env python3
"""Single contributor RankSum propagation and ExcessHet recomputation: command oracle."""
import argparse,hashlib,json,pathlib,subprocess
R=pathlib.Path(__file__).resolve().parents[1];F=R/'tests/work/native-strands/forward';J=R/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar'
p=argparse.ArgumentParser();p.add_argument('--out',required=True,type=pathlib.Path);p.add_argument('--prepare-only',action='store_true');p.add_argument('--verify-prepared',action='store_true');a=p.parse_args();O=a.out.resolve()
PIN='882e180707e0e6887885853fc486fa54098620fe9a80bdcdaaa655c7e3861365';assert hashlib.sha256(J.read_bytes()).hexdigest()==PIN
keys=['BaseQRankSum','MQRankSum','ReadPosRankSum'];EX=R/'target/debug/examples/native_joint_dev';MERGE=R/'target/debug/examples/native_combine_gvcfs_dev'
def run(cmd,env=None):return subprocess.run(list(map(str,cmd)),env=env,capture_output=True,text=True,timeout=120)
def rows(path):return [l.split('\t') for l in path.read_text().splitlines() if not l.startswith('#')]
def snp(path):return next(f for f in rows(path) if f[4]!='<NON_REF>')
def info(f):return dict(x.split('=',1) for x in f[7].split(';'))
def hashes(d):return {n:hashlib.sha256((d/n).read_bytes()).hexdigest() for n in ['A.g.vcf','B.g.vcf']}
if not a.verify_prepared:
 O.mkdir(parents=True,exist_ok=False);manifest=[];base=(F/'A.g.vcf').read_text()
 cases=[('baseline',{}),('requested',dict(zip(keys,['-1.275','0','1.375']))),('zero',dict(zip(keys,['0','-0.0','0.000']))),('negative',dict(zip(keys,['-0.012345','-9.9995','-1.2345']))),('fixed_edges',dict(zip(keys,['0.9995','0.009995','1.005']))),('tiny',dict(zip(keys,['1e-20','-1e-21','0.000012345'])))]
 cases += [('absent_'+str(mask),{k:None for i,k in enumerate(keys) if mask & (1<<i)}) for mask in range(1,8)]
 cases += [('dot',dict(zip(keys,['.','.','.'])))]
 for name,changes in cases:
  d=O/name;d.mkdir();ls=[]
  for l in base.splitlines():
   if not l.startswith('#') and l.split('\t')[4]!='<NON_REF>':
    f=l.split('\t');v=info(f);v['ExcessHet']='17.125'
    for k,val in changes.items():
     if val is None:v.pop(k)
     else:v[k]=val
    f[7]=';'.join(k+'='+val for k,val in v.items());l='\t'.join(f)
   ls.append(l)
  (d/'A.g.vcf').write_text('\n'.join(ls)+'\n');(d/'B.g.vcf').write_bytes((F/'B.g.vcf').read_bytes())
  result=dict(case=name,input_changes=changes,hashes=hashes(d))
  for tool,params in [('CombineGVCFs',['-V',d/'A.g.vcf','-V',d/'B.g.vcf','-O',d/'original.g.vcf']),('GenotypeGVCFs',['-V',d/'original.g.vcf','-O',d/'original.vcf'])]:
   r=run(['java','-XX:-UsePerfData','-Xmx512m','-jar',J,tool,'-R',F/'ref.fa',*params]);(d/(tool+'.stderr')).write_text(r.stderr)
   if r.returncode:result['original_error']=tool;break
  if 'original_error' not in result:result.update(merged=info(snp(d/'original.g.vcf')),final=info(snp(d/'original.vcf')))
  manifest.append(result)
 (O/'prepared.json').write_text(json.dumps(manifest,indent=2)+'\n')
else:manifest=json.loads((O/'prepared.json').read_text())
if a.prepare_only:
 print(json.dumps([{k:v for k,v in c.items() if k!='hashes'} for c in manifest],indent=2));raise SystemExit
for c in manifest:
 d=O/c['case'];assert hashes(d)==c['hashes']
 if 'original_error' in c:
  before=set(d.iterdir());r=run([EX,F/'ref.fa',d/'A.g.vcf',d/'B.g.vcf',d/'rust.vcf'],{'PATH':''});assert r.returncode==2 and set(d.iterdir())==before;c['rust_refused']=True;continue
 for exe,dest in [(MERGE,d/'rust.g.vcf'),(EX,d/'rust.vcf')]:
  r=run([exe,F/'ref.fa',d/'A.g.vcf',d/'B.g.vcf',dest],{'PATH':''});assert r.returncode==0,(c['case'],r.stderr)
 mid=info(snp(d/'rust.g.vcf'));actual=info(snp(d/'rust.vcf'));gold=c['final'];assert mid==c['merged'],(c['case'],mid,c['merged'])
 assert set(gold)==set(actual) and actual=={k:gold[k] for k in actual},(c['case'],actual,gold)
 f=snp(d/'rust.vcf');g=snp(d/'original.vcf');assert f==g,c['case']
 assert actual['ExcessHet']=='0.0000' and mid['ExcessHet']=='17.13';c['matched']=True
 for k in keys:assert (k in actual)==(k in gold)
 assert hashes(d)==c['hashes']
refusals=[]
for label,value in [('nan','NaN'),('infinite','Infinity'),('list','1,2'),('budget','1001'),('empty','')]:
 d=O/('reject_'+label);d.mkdir();text=(O/'baseline/A.g.vcf').read_text();ls=[]
 for line in text.splitlines():
  if not line.startswith('#') and line.split('\t')[4]!='<NON_REF>':
   f=line.split('\t');v=info(f);v['BaseQRankSum']=value;f[7]=';'.join(k+'='+val for k,val in v.items());line='\t'.join(f)
  ls.append(line)
 (d/'A.g.vcf').write_text('\n'.join(ls)+'\n');before=set(d.iterdir())
 for exe,suffix in [(MERGE,'g.vcf'),(EX,'vcf')]:
  r=run([exe,F/'ref.fa',d/'A.g.vcf',O/'baseline/B.g.vcf',d/('new.'+suffix)],{'PATH':''});assert r.returncode==2 and set(d.iterdir())==before,(label,r.stderr)
 refusals.append(label)
(O/'verification.json').write_text(json.dumps(dict(jar_sha256=PIN,cases=manifest,refusals=refusals,remaining_info=[]),indent=2)+'\n');print('Final INFO command cases verified; all final data columns matched')
