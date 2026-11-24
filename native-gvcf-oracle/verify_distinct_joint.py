#!/usr/bin/env python3
"""Actual pure Rust full-retention command versus pinned complete original rows."""
import argparse, hashlib, json, os, pathlib, subprocess
R=pathlib.Path(__file__).resolve().parents[1]
p=argparse.ArgumentParser();p.add_argument('--prepared',type=pathlib.Path,default=R/'tests/work/distinct-alt');p.add_argument('--out',required=True,type=pathlib.Path);a=p.parse_args();O=a.out.resolve();O.mkdir(parents=True,exist_ok=False);F=a.prepared.resolve()
J=R/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar';PIN='882e180707e0e6887885853fc486fa54098620fe9a80bdcdaaa655c7e3861365';assert hashlib.sha256(J.read_bytes()).hexdigest()==PIN
EX=R/'target/debug/examples/native_distinct_joint_dev';MERGE=R/'target/debug/examples/native_distinct_merge_dev'
def run(cmd,env=None):return subprocess.run(list(map(str,cmd)),capture_output=True,text=True,env=env,timeout=120)
def ok(cmd,env=None):
 r=run(cmd,env);assert r.returncode==0,(cmd,r.stderr[-2500:]);return r.stdout
def rows(p):return [l for l in p.read_text().splitlines() if not l.startswith('#')]
def java(tool,ref,*args):ok(['java','-XX:-UsePerfData','-Xmx512m','-jar',J,tool,'-R',ref,*args])
def snapshot(d):return {str(p.relative_to(d)):p.read_bytes() for p in d.rglob('*') if p.is_file()}
def compare(name,ref,inputs):
 d=O/name;d.mkdir();results=[]
 for order in ['AB','BA']:
  original=d/(order+'.original.g.vcf');rust_merge=d/(order+'.rust.g.vcf');gold=d/(order+'.original.vcf');actual=d/(order+'.rust.vcf')
  java('CombineGVCFs',ref,'-V',inputs[order[0]],'-V',inputs[order[1]],'-O',original)
  ok([MERGE,ref,inputs[order[0]],inputs[order[1]],rust_merge],{'PATH':''});assert rows(rust_merge)==rows(original)
  java('GenotypeGVCFs',ref,'-V',original,'-O',gold)
  ok([EX,ref,inputs[order[0]],inputs[order[1]],actual],{'PATH':''})
  assert rows(actual)==rows(gold),(name,order,rows(actual),rows(gold))
  # Independent parser validates header Number=A/R/G and samples, not only text comparison.
  ok([R/'upstream/csi-oracle-venv/bin/python','-c',"import pysam,sys;v=pysam.VariantFile(sys.argv[1]);r=list(v);assert len(r)==1;assert len(r[0].alts)==2;assert len(r[0].info['AC'])==2;assert all(len(s['AD'])==3 and len(s['PL'])==6 for s in r[0].samples.values())",actual])
  java('GenotypeGVCFs',ref,'-V',rust_merge,'-O',d/(order+'.java-on-rust.vcf'));assert rows(d/(order+'.java-on-rust.vcf'))==rows(gold)
  before=snapshot(d);rr=run([EX,ref,inputs['A'],inputs['B'],actual],{'PATH':''});assert rr.returncode==2 and snapshot(d)==before
  results.append(dict(order=order,merged=rows(rust_merge),final=rows(actual)))
 return dict(case=name,orders=results)
manifest=json.loads((F/'prepared.json').read_text());results=[]
for name,c in manifest.items():
 d=F/name
 for n,h in c['hashes'].items():assert hashlib.sha256((d/n).read_bytes()).hexdigest()==h
 results.append(compare(name,d/'ref.fa',{s:d/(s+'.g.vcf') for s in ['A','B']}))
 for n,h in c['hashes'].items():assert hashlib.sha256((d/n).read_bytes()).hexdigest()==h
# Modified diagnostic inputs are separate from native evidence.
base=F/'distinct_alt';copies=O/'diagnostic-inputs';copies.mkdir()
texts={s:(base/(s+'.g.vcf')).read_text() for s in ['A','B']}
a_rows=rows(base/'A.g.vcf');b_snp=next(l for l in rows(base/'B.g.vcf') if l.split('\t')[4]!='<NON_REF>')
b_equal='\n'.join([l for l in texts['B'].splitlines() if l.startswith('#')]+[b_snp if l.split('\t')[4]!='<NON_REF>' else l for l in a_rows])+'\n'
(copies/'equal-B.g.vcf').write_text(b_equal)
results.append(compare('equal-start',base/'ref.fa',{'A':base/'A.g.vcf','B':copies/'equal-B.g.vcf'}))
assert results[-1]['orders'][0]['final'][0].split('\t')[4]!=results[-1]['orders'][1]['final'][0].split('\t')[4]
def edit(text,fn):
 ls=[]
 for l in text.splitlines():
  if not l.startswith('#') and l.split('\t')[4]!='<NON_REF>':
   f=l.split('\t');s=f[9].split(':');info=dict(x.split('=',1) for x in f[7].split(';'));fn(f,s,info);f[9]=':'.join(s);f[7]=';'.join(k+'='+v for k,v in info.items());l='\t'.join(f)
  ls.append(l)
 return '\n'.join(ls)+'\n'
def depth_edit(ref,alt):
 def change(f,s,i):
  s[1]=f'{ref},{alt},0';s[2]=str(ref+alt);s[3]='80';s[4]='80,0,80,90,100,120';s[5]=f'{ref},0,{alt},0';i['DP']=str(ref+alt);i['RAW_MQandDP']=f'{(ref+alt)*2600},{ref+alt}';i['ExcessHet']='17.125';i['BaseQRankSum']='-1.275';i['MQRankSum']='0.0';i['ReadPosRankSum']='1.375'
 return change
for name,ads in [('depth-restricted',[(9,1),(8,2)]),('depth-fallback',[(9,1),(9,1)])]:
 inputs={}
 for s,ad in zip(['A','B'],ads):
  path=copies/(name+s+'.g.vcf');path.write_text(edit(texts[s],depth_edit(*ad)));inputs[s]=path
 results.append(compare(name,base/'ref.fa',inputs))
# Both contributors have the same strand imbalance: pooled FS must not be zero.
inputs={}
for sample in ['A','B']:
 def bias(f,v,i):v[5]='9,3,2,10'
 path=copies/('biased-'+sample+'.g.vcf');path.write_text(edit(texts[sample],bias));inputs[sample]=path
results.append(compare('pooled-strand-bias',base/'ref.fa',inputs))
assert 'FS=0.000;' not in results[-1]['orders'][0]['final'][0]

# Production entry rejects trimming/no-call and high-QD rather than silently emitting subset rows.
negative=[]
for name,pl in [('trim','8,0,80,90,100,120'),('low-confidence','1,0,1,90,100,120')]:
 inputs={}
 for s in ['A','B']:
  def change(f,v,i):
   if s=='B' or name=='low-confidence':v[3]=pl.split(',')[0];v[4]=pl
  path=copies/(name+s+'.g.vcf');path.write_text(edit(texts[s],change));inputs[s]=path
 before=snapshot(O);dest=O/(name+'.vcf');rr=run([EX,base/'ref.fa',inputs['A'],inputs['B'],dest],{'PATH':''});assert rr.returncode==2 and snapshot(O)==before,(name,rr.stderr);negative.append(dict(case=name,error=rr.stderr.strip()))
 gold_merge=O/(name+'.original.g.vcf');gold_final=O/(name+'.original.vcf')
 java('CombineGVCFs',base/'ref.fa','-V',inputs['A'],'-V',inputs['B'],'-O',gold_merge)
 java('GenotypeGVCFs',base/'ref.fa','-V',gold_merge,'-O',gold_final)
 original_rows=rows(gold_final)
 assert (len(original_rows)==1 and len(original_rows[0].split('\t')[4].split(','))==1) if name=='trim' else not original_rows
 negative[-1]['original_rows']=original_rows
# High QUAL, AD-depth 2 per contributor is still legal merge input; four SB counts total >2 required.
inputs={}
for s in ['A','B']:
 def high(f,v,i):
  v[1]='2,2,0';v[2]='4';v[5]='2,0,2,0';i['DP']='4';i['RAW_MQandDP']='14400,4'
 path=copies/('high-qd'+s+'.g.vcf');path.write_text(edit(texts[s],high));inputs[s]=path
before=snapshot(O);rr=run([EX,base/'ref.fa',inputs['A'],inputs['B'],O/'high.vcf'],{'PATH':''});assert rr.returncode==2 and 'QD >=35' in rr.stderr and snapshot(O)==before;negative.append(dict(case='high-QD',error=rr.stderr.strip()))
for suffix in ['.g.vcf','.vcf.gz','.gvcf','']:
 dest=O/('wrong'+suffix);before=snapshot(O);rr=run([EX,base/'ref.fa',base/'A.g.vcf',base/'B.g.vcf',dest],{'PATH':''});assert rr.returncode==2 and snapshot(O)==before;negative.append(dict(case='format'+suffix,error=rr.stderr.strip()))
for suffix in ['.idx','.tbi','.csi']:
 dest=O/('side'+suffix+'.vcf');path=pathlib.Path(str(dest)+suffix);path.write_text('keep');before=snapshot(O);rr=run([EX,base/'ref.fa',base/'A.g.vcf',base/'B.g.vcf',dest],{'PATH':''});assert rr.returncode==2 and snapshot(O)==before;negative.append(dict(case=suffix,error=rr.stderr.strip()))
(O/'verification.json').write_text(json.dumps(dict(jar_sha256=PIN,native_input_hashes=manifest,cases=results,refusals=negative,scope='all final data rows exact; two unmodified producer pairs plus four explicit diagnostic pairs'),indent=2)+'\n');print('12 complete Rust final-row comparisons; original intermediate/downstream and independent VCF parsing; 10 refusal cases; no-overwrite pass')
