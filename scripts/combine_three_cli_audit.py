#!/usr/bin/env python3
"""Saved original three-sample single-SNP inputs and frozen rows; no oracle/caller/BAM."""
import argparse,hashlib,itertools,json,subprocess
from pathlib import Path
R=Path(__file__).resolve().parents[1];p=argparse.ArgumentParser();p.add_argument('--out',required=True,type=Path);a=p.parse_args();O=a.out.resolve();O.mkdir(parents=True,exist_ok=False)
F=R/'tests/work/three-native';manifest=json.loads((F/'prepared.json').read_text());old=json.loads((R/'tests/work/three-native-verify/verification.json').read_text());joint=json.loads((R/'tests/work/three-joint-final/verification.json').read_text());B=R/'target/debug/gatkrs'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def rows(p):return [l for l in p.read_text().splitlines() if not l.startswith('#')]
def run(c):return subprocess.run(list(map(str,c)),capture_output=True,text=True,timeout=30,env={'PATH':''})
def cmd(d,inputs,out,opt=True):return [B,'CombineGVCFs','--rust-experimental','true','-R',d/'ref.fa',*[v for i in inputs for v in ['-V',i]],'-O',out,'--create-output-variant-index','false']+(['--rust-three-sample','true'] if opt else [])
checks=[];guards=[];hashes={}
for name in ['single','same_alt']:
 d=F/name;expected=next(c for c in old['cases'] if c['case']==name);j=next(c for c in joint['cases'] if c['case']==name)
 for file in ['ref.fa','A.g.vcf','B.g.vcf','C.g.vcf','original.g.vcf','original.vcf']:
  filehash=sha(d/file);assert filehash==manifest[name]['hashes'][file];hashes[str(d/file)]=filehash
 for order in itertools.permutations('ABC'):
  key=''.join(order);out=O/(name+'-'+key);out.mkdir();inputs=[d/(s+'.g.vcf') for s in order];e=next(r for r in expected['results'] if r['order']==key);je=next(r for r in j['results'] if r['order']==key)
  m=out/'merged.g.vcf';q=run(cmd(d,inputs,m));assert q.returncode==0,q.stderr;assert rows(m)==e['original_intermediate_rows'];assert next(l for l in m.read_text().splitlines() if l.startswith('#CHROM')).split('\t')[9:]==list('ABC')
  assert '##source=gatk-rust-native-combine-dev' in m.read_text() and 'ID=CombineGVCFs,' not in m.read_text()
  im=out/'internal-merge.vcf';q=run([R/'target/debug/examples/native_three_merge_dev',d/'ref.fa',*inputs,im]);assert q.returncode==0,q.stderr;assert rows(im)==rows(m)
  jf=out/'internal-final.vcf';q=run([R/'target/debug/examples/native_three_joint_dev',d/'ref.fa',*inputs,jf]);assert q.returncode==0,q.stderr;assert rows(jf)==je['java_final_rows']
  dest=out/'public-final.vcf';q=run([B,'GenotypeGVCFs','--rust-experimental','true','-R',d/'ref.fa','-V',m,'-O',dest,'--create-output-variant-index','false']);assert q.returncode!=0 and not dest.exists();guards.append({'case':name+key+'-independent-genotype-closed','error':q.stderr.strip()})
  checks.append({'case':name,'order':key,'merged_rows':rows(m),'internal_final_rows':rows(jf),'samples':['A','B','C'],'public_merge_sha256':sha(m),'independent_public_genotype':False})
  before=m.read_bytes();q=run(cmd(d,inputs,m));assert q.returncode!=0 and m.read_bytes()==before;guards.append(name+key+'-overwrite')
d=F/'same_alt';inputs=[d/(s+'.g.vcf') for s in 'ABC']
def reject(name,command,out):
 q=run(command);assert q.returncode!=0 and not out.exists(),(name,q.stderr);guards.append({'case':name,'error':q.stderr.strip()})
for name,paths,extra,opt in [('default',inputs,[],False),('two',inputs[:2],[],True),('four',inputs+[inputs[0]],[],True),('duplicate',inputs[:2]+[inputs[0]],[],True),('region',inputs,['--rust-region-input','true'],True),('rust-pair',inputs,['--rust-input-mode','rust-pair'],True),('CSI',inputs,['--rust-index-format','CSI'],True),('duplicate_option',inputs,['--rust-three-sample','true'],True)]:
 out=O/(name+'.g.vcf');reject(name,cmd(d,paths,out,opt)+extra,out)
diff=F/'different_alt';out=O/'different-alt.g.vcf';reject('different-alt',cmd(diff,[diff/(s+'.g.vcf') for s in 'ABC'],out),out)
for name,transform in [('late',lambda s:s+'broken\n'),('header',lambda s:s.replace('#CHROM','##unknown=x\n#CHROM')),('gap',lambda s:'\n'.join(l for l in s.splitlines() if l!=next(x for x in s.splitlines() if not x.startswith('#')))+'\n')]:
 path=O/(name+'.input.gvcf');path.write_text(transform(inputs[2].read_text()));out=O/(name+'.g.vcf');reject(name,cmd(d,inputs[:2]+[path],out),out)
for suffix in ['.tbi','.csi','.idx']:
 out=O/('side'+suffix+'.g.vcf');side=Path(str(out)+suffix);side.write_text('keep');reject('side'+suffix,cmd(d,inputs,out),out);assert side.read_text()=='keep'
out=O/'race.g.vcf';jobs=[subprocess.Popen(list(map(str,cmd(d,inputs,out))),stdout=subprocess.PIPE,stderr=subprocess.PIPE,env={'PATH':''}) for _ in range(2)]
for q in jobs:q.communicate(timeout=30)
assert sorted(q.returncode for q in jobs)==[0,2];assert rows(out)==rows(d/'original.g.vcf');guards.append('race')
assert hashes=={p:sha(Path(p)) for p in hashes}
(O/'results.json').write_text(json.dumps({'input_hashes':hashes,'checks':checks,'guards':guards,'frozen_merge_oracle_sha256':sha(R/'tests/work/three-native-verify/verification.json'),'frozen_joint_oracle_sha256':sha(R/'tests/work/three-joint-final/verification.json'),'scope':'public three-sample merge only; internal joint comparison is not an independent merged-input command','new_BAM_or_caller_or_Java':False},indent=2)+'\n');print('PASS',len(checks),'complete public/internal merge and internal joint comparisons;',len(guards),'guards')
