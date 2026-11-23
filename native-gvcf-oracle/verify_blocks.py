#!/usr/bin/env python3
"""Direct original-record comparison for an isolated native reference-block decoder."""
import argparse,hashlib,json,pathlib,subprocess
R=pathlib.Path(__file__).resolve().parents[1]
p=argparse.ArgumentParser();p.add_argument('--fixture',type=pathlib.Path,default=R/'tests/work/native-gvcf-reproduced');p.add_argument('--out',required=True,type=pathlib.Path);a=p.parse_args()
D=a.fixture.resolve();O=a.out.resolve();O.mkdir(parents=True,exist_ok=False)
EX=R/'target/debug/examples/native_reference_block_dev'
files=[D/n for n in ['A.g.vcf','B.g.vcf','joined.g.vcf','calls.vcf']]
before={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in files}
def records(p):return [l.split('\t') for l in p.read_text().splitlines() if not l.startswith('#')]
def end(f):return int(f[7][4:]) if f[7].startswith('END=') else int(f[1])
def fields(f,index):return dict(zip(f[8].split(':'),f[index].split(':')))
def run(args):return subprocess.run([EX,*map(str,args)],env={'PATH':''},capture_output=True,text=True,timeout=10)
def expected(f,index):
 s=fields(f,index)
 return '\t'.join([f[1],str(end(f)),s['DP'],s['MIN_DP'],s['GQ'],s['PL']])
sources=[records(D/'A.g.vcf'),records(D/'B.g.vcf')]
unequal=[];source_count=0
for name,rows in zip(['A','B'],sources):
 for f in rows:
  if f[4]!='<NON_REF>':continue
  r=run(['producer',f[1],f[7],f[8],f[9],f[1],end(f)]);assert r.returncode==0,r.stderr
  assert r.stdout.strip()==expected(f,9);source_count+=1
  s=fields(f,9)
  if s['DP']!=s['MIN_DP']:unequal.append(dict(sample=name,start=f[1],end=end(f),evidence=s))
comparisons=0;singleton=0
for f in records(D/'joined.g.vcf'):
 if f[4]!='<NON_REF>':continue
 singleton+=f[7]=='.'
 for i,rows in enumerate(sources):
  source=[x for x in rows if x[4]=='<NON_REF>' and int(x[1])<=int(f[1]) and end(x)>=end(f)]
  assert len(source)==1,(f,source)
  s=source[0]
  r=run(['producer',s[1],s[7],s[8],s[9],f[1],end(f)])
  assert r.returncode==0 and r.stdout.strip()==expected(f,9+i),(f,s,r)
  c=run(['combined',f[1],f[7],f[8],f[9+i],f[1],end(f)])
  assert c.returncode==0 and c.stdout==r.stdout,(f,c,r)
  comparisons+=1
bad=[
 ['producer','1','.','GT:DP:GQ:MIN_DP:PL','0/0:8:0:0:0,0,0','1','1'],
 ['producer','1','END=2','GT:DP:GQ:MIN_DP:PL','0/0:8:0:9:0,0,0','1','2'],
 ['producer','1','END=2','GT:DP:GQ:MIN_DP:PL','0/0:8:30:0:0,30,300','1','2'],
 ['producer','1','END=2','GT:DP:GQ:MIN_DP:PL','0/0:8:0:0:0,1,1','1','2'],
 ['producer','1','END=2','GT:DP:GQ:MIN_DP:PL','0/0:8:100:8:0,100,300','1','2'],
 ['producer','1','END=2','GT:DP:GQ:MIN_DP:PL','0/0:8:0:0:0,0,0','1','3'],
 ['combined','1','.','GT:DP:GQ:MIN_DP:PL','0/0:8:0:0:0,0,0','1','1'],
 ['producer','1','END=2','GT:DP:GQ:MIN_DP:PL:SB','0/0:8:0:0:0,0,0:0,0,0,0','1','2'],
]
for case in bad:
 r=run(case);assert r.returncode==2 and not r.stdout,(case,r)
# Whole original inputs remain explicitly rejected, without alteration or output.
merged=O/'unchanged-native.g.vcf'
r=subprocess.run([R/'target/debug/examples/combine_gvcfs_dev',D/'ref.fa',D/'A.g.vcf',D/'B.g.vcf',merged],env={'PATH':''},capture_output=True,text=True,timeout=10)
assert r.returncode==2 and not merged.exists()
after={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in files};assert before==after
report=dict(synthetic_only=True,input_and_oracle_hashes=before,native_counts=[len(x) for x in sources],original_merged_records=len(records(D/'joined.g.vcf')),original_final_records=len(records(D/'calls.vcf')),producer_blocks_decoded=source_count,original_cut_sample_comparisons=comparisons,implicit_singleton_records=singleton,unequal_depth_blocks=unequal,refusals=len(bad),whole_file_rust_refusal=r.stderr.strip(),whole_file_admission_changed=False,remaining=['Native header/65 GQ bands and provenance parsing','SNP QUAL/INFO/FORMAT SB handling','Native GQ99 vs retained PL465 projection','Whole-file merge and downstream interoperability not yet supported'])
(O/'verification.json').write_text(json.dumps(report,indent=2)+'\n')
print(f'{source_count} untouched producer blocks; {comparisons} original cut sample comparisons; {singleton} implicit singleton records; 8 refusals; whole native input still rejected')
