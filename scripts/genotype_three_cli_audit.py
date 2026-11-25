#!/usr/bin/env python3
"""Direct merged-file three-sample validation; frozen oracles, no merge/caller reruns."""
import argparse,hashlib,json,subprocess
from pathlib import Path
R=Path(__file__).resolve().parents[1];p=argparse.ArgumentParser();p.add_argument('--out',type=Path,required=True);a=p.parse_args();O=a.out.resolve();O.mkdir(parents=True,exist_ok=False)
B=R/'target/debug/gatkrs';oracle=json.loads((R/'docs/combine-three-cli-results.json').read_text());checks=[];guards=[];hashes={}
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def rows(p):return [l for l in p.read_text().splitlines() if not l.startswith('#')]
def cmd(ref,src,out,opt=True):return list(map(str,[B,'GenotypeGVCFs','--rust-experimental','true','-R',ref,'-V',src,'-O',out,'--create-output-variant-index','false']))+(['--rust-three-sample','true'] if opt else [])
def run(c):return subprocess.run(c,capture_output=True,text=True,timeout=30,env={'PATH':''})
for c in oracle['checks']:
 name,key=c['case'],c['order'];ref=R/'tests/work/three-native'/name/'ref.fa';assert sha(ref)==oracle['input_hashes'][str(ref)];hashes[str(ref)]=sha(ref)
 for producer,src in [('original',R/'tests/work/three-native-verify'/name/(key+'.original.g.vcf')),('rust',R/'tests/work/combine-three-cli-v1'/(name+'-'+key)/'merged.g.vcf')]:
  assert rows(src)==c['merged_rows']
  if producer=='rust':assert sha(src)==c['public_merge_sha256']
  hashes[str(src)]=sha(src);out=O/(name+'-'+key+'-'+producer+'.vcf');q=run(cmd(ref,src,out));assert q.returncode==0,q.stderr;assert rows(out)==c['internal_final_rows'],(name,key,producer,rows(out),c['internal_final_rows'])
  checks.append({'case':name,'order':key,'producer':producer,'input_sha256':sha(src),'final_rows':rows(out),'samples':next(l for l in out.read_text().splitlines() if l.startswith('#CHROM')).split('\t')[9:]})
  assert checks[-1]['samples']==['A','B','C']
  before=out.read_bytes();q=run(cmd(ref,src,out));assert q.returncode!=0 and out.read_bytes()==before;guards.append(name+key+producer+'-overwrite')
  default=O/(name+'-'+key+'-'+producer+'.default.vcf');q=run(cmd(ref,src,default,False));assert q.returncode!=0 and not default.exists();guards.append(name+key+producer+'-default-closed')
ref=R/'tests/work/three-native/same_alt/ref.fa';source=R/'tests/work/combine-three-cli-v1/same_alt-ABC/merged.g.vcf';text=source.read_text();lines=text.splitlines();header=[l for l in lines if l.startswith('#')];data=[l for l in lines if not l.startswith('#')];site=next(i for i,l in enumerate(data) if ',<NON_REF>' in l)
mutations={'unknown_header':text.replace('#CHROM','##unknown=x\n#CHROM'),'bad_provenance':text.replace('ID=HaplotypeCaller_C,','ID=HaplotypeCaller_Z,'),'late_bad_row':text+'broken\n','gap':'\n'.join(header+data[:1]+data[2:])+'\n','header_order':text.replace('\tA\tB\tC\n','\tA\tC\tB\n')}
for name,sample,field,value in [('missing_DP',11,'DP','.'),('missing_PL',10,'PL','.'),('bad_PL_width',9,'PL','0,1,2'),('bad_AD_alignment',9,'AD','0,24,0'),('typed_GT',11,'GT','0/0'),('missing_sample',11,None,'./.')]:
 d=data.copy();f=d[site].split('\t')
 if field is None:f[sample]=value
 else:
  keys=f[8].split(':');v=f[sample].split(':');v[keys.index(field)]=value;f[sample]=':'.join(v)
 d[site]='\t'.join(f);mutations[name]='\n'.join(header+d)+'\n'
for name,value in mutations.items():
 d=O/name;d.mkdir();src=d/'input.g.vcf';src.write_text(value);out=d/'new.vcf';q=run(cmd(ref,src,out));assert q.returncode!=0 and set(d.iterdir())=={src},(name,q.stderr);guards.append({'name':name,'error':q.stderr.strip()})
for name,extra in [('indexed',['--rust-indexed-reference','true']),('rust_pair',['--rust-input-mode','rust-pair']),('CSI',['--rust-index-format','CSI']),('duplicate',['--rust-three-sample','true'])]:
 out=O/(name+'.vcf');q=run(cmd(ref,source,out)+extra);assert q.returncode!=0 and not out.exists();guards.append(name)
for suffix in ['.idx','.tbi','.csi']:
 out=O/('side'+suffix+'.vcf');side=Path(str(out)+suffix);side.write_text('keep');q=run(cmd(ref,source,out));assert q.returncode!=0 and not out.exists() and side.read_text()=='keep';guards.append('side'+suffix)
out=O/'race.vcf';jobs=[subprocess.Popen(cmd(ref,source,out),stdout=subprocess.PIPE,stderr=subprocess.PIPE,env={'PATH':''}) for _ in range(2)]
for q in jobs:q.communicate(timeout=30)
assert sorted(q.returncode for q in jobs)==[0,2];assert rows(out)==next(c['internal_final_rows'] for c in oracle['checks'] if c['case']=='same_alt');guards.append('race')
assert hashes=={p:sha(Path(p)) for p in hashes}
(O/'results.json').write_text(json.dumps({'checks':checks,'guards':guards,'input_hashes':hashes,'frozen_oracle':'combine-three-cli-results.json','direct_merged_input':True,'single_sample_read_or_remerge':False,'new_BAM_caller_or_Java':False},indent=2)+'\n');print('PASS',len(checks),'complete direct merged-file final comparisons;',len(guards),'guards')
