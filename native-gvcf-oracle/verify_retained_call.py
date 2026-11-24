#!/usr/bin/env python3
"""Automatic ALT retention and projected fields vs full original GenotypeGVCFs."""
import argparse,json,pathlib,subprocess,hashlib,os
R=pathlib.Path(__file__).resolve().parents[1];p=argparse.ArgumentParser();p.add_argument('--out',required=True,type=pathlib.Path);a=p.parse_args();O=a.out.resolve();O.mkdir(parents=True,exist_ok=False)
J=R/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar';PIN='882e180707e0e6887885853fc486fa54098620fe9a80bdcdaaa655c7e3861365';assert hashlib.sha256(J.read_bytes()).hexdigest()==PIN
def run(cmd,stdin=None,env=None):return subprocess.run(list(map(str,cmd)),input=stdin,text=True,capture_output=True,env=env,timeout=120)
def ok(cmd,stdin=None,env=None):
 r=run(cmd,stdin,env);assert r.returncode==0,(cmd,r.stderr[-3000:]);return r.stdout
def rows(p):return [l for l in p.read_text().splitlines() if not l.startswith('#')]
def split(l):
 f=l.split('\t');return f,[dict(zip(f[8].split(':'),v.split(':'))) for v in f[9:]]
rs=O/'probe.rs';rs.write_text('#[path='+json.dumps(str(R/'native-gvcf-oracle/retained_call.rs'))+'] mod core;\n'+'''use std::io::{self,BufRead};fn csv(v:&[u32])->String{v.iter().map(u32::to_string).collect::<Vec<_>>().join(",")}fn main(){for l in io::stdin().lock().lines(){let l=l.unwrap();let v:Vec<u32>=l.split_whitespace().map(|s|s.parse().unwrap()).collect();let pl=std::array::from_fn(|i|std::array::from_fn(|j|v[i*14+j]));let ad=std::array::from_fn(|i|std::array::from_fn(|j|v[i*14+10+j]));match core::call(pl,ad){Ok(None)=>println!("NONE"),Err(e)=>println!("REJECT {e}"),Ok(Some(c))=>{print!("{} {:.2} {}",c.keep.iter().map(usize::to_string).collect::<Vec<_>>().join(","),c.qual,csv(&c.mle));for p in c.samples{print!(" {}/{}:{}:{}:{}",p.gt[0],p.gt[1],p.gq.min(99),csv(&p.pl),csv(&p.ad));}println!();}}}}
''');env=dict(os.environ,CARGO_HOME=str(R/'.cargo'),RUSTUP_HOME=str(R/'.rustup'));ok([R/'.cargo/bin/rustc','--edition=2024',rs,'-o',O/'probe'],env=env)
base=R/'tests/work/distinct-alt/distinct_alt';native=(base/'original.g.vcf').read_text();header='\n'.join(l for l in native.splitlines() if l.startswith('#'))+'\n';original=next(l for l in rows(base/'original.g.vcf') if l.split('\t')[4]!='<NON_REF>');f,ss=split(original)
pairs=[(a,b) for b in range(4) for a in range(b+1)]
def remap(pl,m):return [pl[max(m[a],m[b])*(max(m[a],m[b])+1)//2+min(m[a],m[b])] for a,b in pairs]
cases=[]
# Strong ALT at old index2, variable ALT at index1; retain original six->ten mapping.
for n in range(1,61):
 weak=[n,0,80,90,100,120];w=[weak[i] for i in [0,1,2,3,4,5,3,4,5,5]]
 for swap in [False,True]:
  pls=[list(map(int,ss[0]['PL'].split(','))),w];ads=[list(map(int,s['AD'].split(','))) for s in ss];alts=f[4].split(',')
  if swap:pls=[remap(x,[0,2,1,3]) for x in pls];ads=[[x[0],x[2],x[1],x[3]] for x in ads];alts=[alts[1],alts[0],alts[2]]
  cases.append(dict(n=n,swap=swap,pl=pls,ad=ads,alts=alts))
text=header
for i,c in enumerate(cases):
 q=f.copy();q[1]=str(20+i);q[4]=','.join(c['alts']);q[8]='GT:AD:DP:GQ:PL:SB';q[9:]=['./.:'+','.join(map(str,c['ad'][k]))+':24:99:'+','.join(map(str,c['pl'][k]))+':'+ss[k]['SB'] for k in range(2)];text+='\t'.join(q)+'\n'
(O/'matrix.g.vcf').write_text(text);(O/'ref.fa').write_text('>chr1\n'+'T'*900+'\n');(O/'ref.fa.fai').write_text('chr1\t900\t6\t900\t901\n');(O/'ref.dict').write_text('@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:900\n')
r=run(['java','-XX:-UsePerfData','-Xmx512m','-jar',J,'GenotypeGVCFs','-R',O/'ref.fa','-V',O/'matrix.g.vcf','-O',O/'original.vcf']);(O/'original.stderr').write_text(r.stderr);assert r.returncode==0,r.stderr
expected={int(l.split('\t')[1]):l for l in rows(O/'original.vcf')}
stdin='\n'.join(' '.join(map(str,c['pl'][0]+c['ad'][0]+c['pl'][1]+c['ad'][1])) for c in cases)+'\n';actual=ok([O/'probe'],stdin,{'PATH':''}).splitlines();report=[]
for i,(c,result) in enumerate(zip(cases,actual)):
 gold=expected.get(20+i);assert not result.startswith('REJECT'),(c,result)
 if gold is None:assert result=='NONE';continue
 g,samples=split(gold);v=result.split();keep=list(map(int,v[0].split(',')));assert [c['alts'][k-1] for k in keep[1:]]==g[4].split(','),(c,result,gold)
 assert v[1]==g[5],(c,result,gold);info=dict(t.split('=',1) for t in g[7].split(';'));assert v[2]==info['MLEAC']
 for k in range(2):assert v[3+k]==':'.join(samples[k][x] for x in ['GT','GQ','PL','AD']),(c,result,gold)
 report.append(dict(n=c['n'],swapped=c['swap'],keep=keep,original_row=gold,rust_core=result))
assert any(len(c['keep'])==2 for c in report) and any(len(c['keep'])==3 for c in report)
native=[]
for name in ['distinct_alt','swapped_alt']:
 d=R/'tests/work/distinct-alt'/name;f,ss2=split(next(l for l in rows(d/'original.g.vcf') if l.split('\t')[4]!='<NON_REF>'));pls=[list(map(int,t['PL'].split(','))) for t in ss2];ads=[list(map(int,t['AD'].split(','))) for t in ss2]
 result=ok([O/'probe'],' '.join(map(str,pls[0]+ads[0]+pls[1]+ads[1]))+'\n',{'PATH':''}).strip();g,samples=split(rows(d/'original.vcf')[0]);v=result.split();assert v[0]=='0,1,2' and v[1]==g[5]
 info=dict(t.split('=',1) for t in g[7].split(';'));assert v[2]==info['MLEAC']
 for k in range(2):assert v[3+k]==':'.join(samples[k][x] for x in ['GT','GQ','PL','AD'])
 native.append(dict(case=name,original_row='\t'.join(g),rust_core=result,scope='core fields from original merged native evidence; not Rust full VCF'))
bad=cases[0]['pl'][0]+[12,12,0,1]+cases[0]['pl'][1]+cases[0]['ad'][1]
assert ok([O/'probe'],' '.join(map(str,bad))+'\n',{'PATH':''}).startswith('REJECT retention AD contract')
(O/'verification.json').write_text(json.dumps(dict(jar_sha256=PIN,cases=report,native_core=native,scope='diagnostic merged input; actual original full command; Rust auto-retention core only',matrix_sha256=hashlib.sha256(text.encode()).hexdigest()),indent=2)+'\n');print(len(report),'automatic retention/projection cases exact')
