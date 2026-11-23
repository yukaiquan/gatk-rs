#!/usr/bin/env python3
"""Direct parsed-field differential; site evidence is never reconstructed from projected samples."""
import argparse, hashlib, json, pathlib, subprocess, sys
R=pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0,str(R/'joint-oracle'))
from run import META,HASH
p=argparse.ArgumentParser();p.add_argument('--out',required=True,type=pathlib.Path);a=p.parse_args()
O=a.out.resolve();O.mkdir(parents=True,exist_ok=False)
J=R/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar'
assert hashlib.sha256(J.read_bytes()).hexdigest()==HASH
EXE=R/'target/debug/examples/joint_genotype_projection_dev'
QUAL=R/'target/debug/examples/site_qual_dev'
def execute(cmd,label,env=None):
 r=subprocess.run(list(map(str,cmd)),cwd=R,capture_output=True,text=True,timeout=120,env=env)
 (O/(label+'.stdout')).write_text(r.stdout);(O/(label+'.stderr')).write_text(r.stderr)
 assert r.returncode==0,(label,r.stderr[-3000:]);return r.stdout

def parsed(row):
 f=row.split('\t');keys=f[8].split(':')
 return dict(pos=int(f[1]),qual=f[5],filter=f[6],samples=[dict(zip(keys,v.split(':'))) for v in f[9:]])
def projected(sample,accept):
 args=[sample.get(k,'.') for k in ['DP','GQ','MIN_DP','PL','AD']]
 r=subprocess.run([EXE,*args],env={'PATH':''},capture_output=True,text=True,timeout=10)
 if not accept:
  assert r.returncode==2 and not r.stdout,(args,r);return None
 assert r.returncode==0,(args,r.stderr)
 return dict(zip(['GT','DP','GQ','PL','AD'],r.stdout.strip().split('\t')))
def normalized(sample):return {k:sample.get(k,'.') for k in ['GT','DP','GQ','PL','AD']}
execute([sys.executable,R/'genotype-kernel/probe.py','--out',O/'legacy'],'legacy-probe')
legacy=json.loads((O/'legacy/observed.json').read_text())
legacy_count=0
for name,c in legacy.items():
 if c['output']:
  for inp,out in zip(c['input']['samples'],c['output']['samples']):
   assert projected(inp,True)==normalized(out),(name,inp,out);legacy_count+=1

# One batch, separate positions, strong A keeps each ordinary boundary site retained.
strong=dict(GT='./.',AD='6,6,0',DP='12',GQ='99',PL='99,0,120,130,140,160')
ref=dict(GT='./.',AD='.',DP='12',GQ='30',PL='0,30,300,30,300,300')
flat=dict(GT='./.',AD='.',DP='12',GQ='0',PL='0,0,0,0,0,0')
cases=[]
def case(name,b,accept=True,alt=None):cases.append(dict(name=name,input=[alt or strong,b],accept=accept))
case('missing',{'GT':'./.'})
case('zero',dict(flat,DP='0',MIN_DP='0'))
case('zero_ad',dict(flat,DP='0',AD='0,0,0'))
case('flat_no_ad',flat)
case('flat_ad_ref',dict(flat,AD='12,0,0'))
case('flat_ad_mixed',dict(flat,AD='6,6,0'))
case('gq99',dict(ref,GQ='99',PL='0,99,300,99,300,300'))
case('gq100',dict(ref,GQ='100',PL='0,100,300,100,300,300'),False)
case('missing_gq',dict(ref,GQ='.'),False)
case('inconsistent_gq',dict(ref,GQ='29'),False)
case('dp65535',dict(ref,DP='65535'))
case('dp65536',dict(ref,DP='65536'),False)
case('min_equal',dict(ref,MIN_DP='12'))
case('min_lower',dict(ref,MIN_DP='11'),False)
case('min_zero',dict(ref,MIN_DP='0'),False)
case('unnormalized',dict(ref,PL='5,35,305,35,305,305'),False)
case('tie',dict(ref,GQ='0',PL='0,0,80,90,100,120'),False)
case('partial_flat',dict(flat,PL='0,0,0,1,1,1'),False)
for name,b in [('missing',{'GT':'./.'}),('zero',dict(flat,DP='0')),('flat',dict(flat,AD='12,0,0')),('reference',ref)]:
 case('handoff_'+name,b,alt=dict(strong,GQ='38',PL='38,0,80,90,100,120'))
seq='A'*100
(O/'ref.fa').write_text('>ctg\n'+seq+'\n');(O/'ref.fa.fai').write_text('ctg\t100\t5\t100\t101\n');(O/'ref.dict').write_text('@HD\tVN:1.6\n@SQ\tSN:ctg\tLN:100\n')
keys=['GT','AD','DP','GQ','MIN_DP','PL']
rows=[]
for pos,c in enumerate(cases,1):
 c['pos']=pos
 rows.append('\t'.join(['ctg',str(pos),'.','A','T,<NON_REF>','.','.','.',':'.join(keys)]+[':'.join(s.get(k,'.') for k in keys) for s in c['input']]))
vcf=O/'input.g.vcf';vcf.write_text(META+'A\tB\n'+'\n'.join(rows)+'\n')
outputs={}
for label,flags in [('default',[]),('zero',['--standard-min-confidence-threshold-for-calling','0'])]:
 execute(['java','-XX:-UsePerfData','-Xmx512m','-jar',J,'GenotypeGVCFs','-R',O/'ref.fa','-V',vcf,'-O',O/(label+'.vcf'),*flags],label)
 outputs[label]={v['pos']:v for l in (O/(label+'.vcf')).read_text().splitlines() if not l.startswith('#') for v in [parsed(l)]}
for c in cases:
 out=outputs['zero'].get(c['pos']);c['original']=out;c['default_emitted']=c['pos'] in outputs['default']
 actual=projected(c['input'][1],c['accept']);c['rust_projection']=actual
 if c['accept']:
  assert out is not None,c
  assert actual==normalized(out['samples'][1]),c
  assert projected(c['input'][0],True)==normalized(out['samples'][0]),c
 if c['name'].startswith('handoff_'):
  # Pass original six-PL evidence to AF, before zero/absent projection erases fields.
  evidence=['missing' if 'PL' not in s else s['DP']+':'+s['PL'] for s in c['input']]
  q=execute([QUAL,*evidence],c['name'],{'PATH':''}).split();quality,snp=map(float,q[:2])
  c['qual_evidence']=evidence;c['rust_qual']=quality
  assert f'{quality:.2f}'==out['qual'],c
  assert (quality>=30 and snp>=30)==c['default_emitted'],c
hands={c['name']:c for c in cases if c['name'].startswith('handoff_')}
assert hands['handoff_zero']['rust_qual']!=hands['handoff_missing']['rust_qual']
assert hands['handoff_zero']['rust_projection']==hands['handoff_missing']['rust_projection']
assert hands['handoff_flat']['rust_projection']!=hands['handoff_zero']['rust_projection']
report=dict(jar_sha256=HASH,patch_sha256='2cf17a8efb0b3c586ffa0908948087e364af81c05bc79e1b3ca1087399a058ea',legacy_samples_directly_compared=legacy_count,cases=cases,synthetic_only=True)
(O/'verification.json').write_text(json.dumps(report,indent=2)+'\n')
print(f'{legacy_count} legacy sample projections directly matched; {len(cases)} boundary cases; 4 AF handoffs matched')
