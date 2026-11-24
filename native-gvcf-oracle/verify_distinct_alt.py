#!/usr/bin/env python3
"""Original full-row order oracle and isolated Rust remap; runtime must still refuse."""
import argparse,hashlib,json,os,pathlib,subprocess
R=pathlib.Path(__file__).resolve().parents[1];p=argparse.ArgumentParser();p.add_argument('--prepared',required=True,type=pathlib.Path);p.add_argument('--out',required=True,type=pathlib.Path);a=p.parse_args();F=a.prepared.resolve();O=a.out.resolve();O.mkdir(parents=True,exist_ok=False)
J=R/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar';PIN='882e180707e0e6887885853fc486fa54098620fe9a80bdcdaaa655c7e3861365';assert hashlib.sha256(J.read_bytes()).hexdigest()==PIN
manifest=json.loads((F/'prepared.json').read_text())
def run(cmd,env=None,stdin=None):return subprocess.run(list(map(str,cmd)),capture_output=True,text=True,input=stdin,env=env,timeout=120)
def ok(cmd,env=None,stdin=None):
 r=run(cmd,env,stdin);assert r.returncode==0,(cmd,r.stderr[-3000:]);return r.stdout
def rows(p):return [l for l in p.read_text().splitlines() if not l.startswith('#')]
def snp(p):return next(l for l in rows(p) if l.split('\t')[4]!='<NON_REF>')
def parse(l):
 f=l.split('\t');return f,[f[3]]+f[4].split(','),dict(x.split('=',1) for x in f[7].split(';')) if f[7]!='.' else {},[dict(zip(f[8].split(':'),v.split(':'))) for v in f[9:]]
def canonical(l):
 f,als,info,ss=parse(l);result=[]
 for s in ss:
  s=dict(s)
  for key in ['AD']:
   if key in s and s[key]!='.':s[key]=sorted(zip(als,s[key].split(',')))
  if 'PL' in s:
   v=s['PL'].split(',');assert len(v)==len(als)*(len(als)+1)//2
   s['PL']=sorted((tuple(sorted([als[x],als[y]])),v[y*(y+1)//2+x]) for y in range(len(als)) for x in range(y+1))
  if s['GT']!='./.':s['GT']=sorted(als[int(x)] for x in s['GT'].split('/'))
  result.append(s)
 for k in ['AC','AF','MLEAC','MLEAF']:
  if k in info:info[k]=sorted(zip(als[1:],info[k].split(',')))
 return f[:4]+[sorted(als[1:])]+f[5:7]+[info,result]
probe=O/'remap.rs';probe.write_text('#[path='+json.dumps(str(R/'native-gvcf-oracle/allele_remap.rs'))+'] mod remap;\nuse std::io::{self,BufRead};fn main(){for l in io::stdin().lock().lines(){let l=l.unwrap();let v:Vec<_>=l.split_whitespace().collect();let ad=std::array::from_fn(|i|v[3+i].parse().unwrap());let pl=std::array::from_fn(|i|v[6+i].parse().unwrap());match remap::remap(v[0].as_bytes()[0],[v[1].as_bytes()[0],v[2].as_bytes()[0]],ad,pl){Ok((a,p))=>println!("{}\\t{}",a.iter().map(u32::to_string).collect::<Vec<_>>().join(","),p.iter().map(u32::to_string).collect::<Vec<_>>().join(",")),Err(_)=>println!("REJECT")}}}\n')
env=dict(os.environ,CARGO_HOME=str(R/'.cargo'),RUSTUP_HOME=str(R/'.rustup'));ok([R/'.cargo/bin/rustc','--edition=2024',probe,'-o',O/'remap'],env)
report=[]
for name,c in manifest.items():
 d=F/name;out=O/name;out.mkdir()
 for n,h in c['hashes'].items():assert hashlib.sha256((d/n).read_bytes()).hexdigest()==h
 commands=[]
 for order in ['AB','BA']:
  merged=out/(order+'.g.vcf');final=out/(order+'.vcf')
  for tool,args in [('CombineGVCFs',['-V',d/(order[0]+'.g.vcf'),'-V',d/(order[1]+'.g.vcf'),'-O',merged]),('GenotypeGVCFs',['-V',merged,'-O',final])]:
   cmd=['java','-XX:-UsePerfData','-Xmx512m','-jar',J,tool,'-R',d/'ref.fa',*args];r=run(cmd);(out/(order+'-'+tool+'.stderr')).write_text(r.stderr);assert r.returncode==0,r.stderr;commands.append(list(map(str,cmd)))
  f,als,inf,samples=parse(snp(merged));assert len(als)==4 and als[-1]=='<NON_REF>' and 'MLEAC' not in inf and 'MLEAF' not in inf
  final_f,final_als,final_info,final_samples=parse(snp(final));assert final_als==als[:-1]
  for i,sample in enumerate(['A','B']):
   sf,sa,si,ss=parse(snp(d/(sample+'.g.vcf')));s=ss[0];payload=' '.join([sa[1],*als[1:3],*s['AD'].split(','),*s['PL'].split(',')])+'\n'
   ad,pl=ok([O/'remap'],{'PATH':''},payload).strip().split('\t');assert ad==samples[i]['AD'] and pl==samples[i]['PL']
   assert samples[i]['SB']==s['SB'];assert final_samples[i]['AD']==','.join(ad.split(',')[:-1]) and final_samples[i]['PL']==','.join(pl.split(',')[:6])
   assert final_samples[i]['GT']=='0/'+str(final_als.index(sa[1]))
  for k in ['AC','AF','MLEAC','MLEAF']:assert len(final_info[k].split(','))==2
  for exe,suffix in [('native_combine_gvcfs_dev','g.vcf'),('native_joint_dev','vcf')]:
   before=set(out.iterdir());r=run([R/'target/debug/examples'/exe,d/'ref.fa',d/(order[0]+'.g.vcf'),d/(order[1]+'.g.vcf'),out/('rust-'+order+'.'+suffix)],{'PATH':''});assert r.returncode==2 and 'different ALT' in r.stderr and set(out.iterdir())==before
 for suffix in ['g.vcf','vcf']:
  assert list(map(canonical,rows(out/('AB.'+suffix))))==list(map(canonical,rows(out/('BA.'+suffix))))
  assert rows(out/('AB.'+suffix))==rows(d/('original.'+suffix))
 for n,h in c['hashes'].items():assert hashlib.sha256((d/n).read_bytes()).hexdigest()==h
 report.append(dict(case=name,hashes=c['hashes'],producer=[snp(d/'A.g.vcf'),snp(d/'B.g.vcf')],orders={order:dict(intermediate_rows=rows(out/(order+'.g.vcf')),final_rows=rows(out/(order+'.vcf'))) for order in ['AB','BA']},raw_order_equal={suffix:rows(out/('AB.'+suffix))==rows(out/('BA.'+suffix)) for suffix in ['g.vcf','vcf']},canonical_all_rows_equal=True,rust_component_AD_PL_exact=True,runtime_refused_both_orders=True,commands=commands))
negative=['A A A 12 12 0 80 0 80 90 100 120','G A C 12 12 0 80 0 80 90 100 120','A A C 12 12 1 80 0 80 90 100 120']
assert ok([O/'remap'],{'PATH':''},'\n'.join(negative)+'\n').splitlines()==['REJECT']*3
(O/'verification.json').write_text(json.dumps(dict(jar_sha256=PIN,scope='diagnostic only; runtime remains closed',cases=report,component_refusals=negative),indent=2)+'\n');print('2 native different-ALT pairs, original full-row order comparison, 8 exact Rust AD/PL projections; runtime safely refuses')
