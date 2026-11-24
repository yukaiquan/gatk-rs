#!/usr/bin/env python3
"""Native default empty/one/two ALT outcomes, diagnostic boundary and refusal separation."""
import pathlib,subprocess,json,hashlib,argparse
R=pathlib.Path(__file__).resolve().parents[1];p=argparse.ArgumentParser();p.add_argument('--prepared',required=True,type=pathlib.Path);p.add_argument('--out',required=True,type=pathlib.Path);a=p.parse_args();O=a.out.resolve();O.mkdir(parents=True,exist_ok=False);F=a.prepared.resolve()
J=R/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar';PIN='882e180707e0e6887885853fc486fa54098620fe9a80bdcdaaa655c7e3861365';assert hashlib.sha256(J.read_bytes()).hexdigest()==PIN
EX=R/'target/debug/examples/native_distinct_joint_dev';MERGE=R/'target/debug/examples/native_distinct_merge_dev';cases=[];refusals=[]
def run(cmd,env=None):return subprocess.run(list(map(str,cmd)),env=env,capture_output=True,text=True,timeout=120)
def ok(cmd,env=None):
 r=run(cmd,env);assert r.returncode==0,(cmd,r.stderr[-3000:]);return r.stdout
def rows(p):return [l for l in p.read_text().splitlines() if not l.startswith('#')]
def java(tool,ref,*args):ok(['java','-XX:-UsePerfData','-Xmx512m','-jar',J,tool,'-R',ref,*args])
def snapshot(d):return {str(p):p.read_bytes() for p in d.rglob('*') if p.is_file()}
def compare(name,ref,inputs,kind):
 d=O/name;d.mkdir();result=[];hashes={k:hashlib.sha256(p.read_bytes()).hexdigest() for k,p in inputs.items()}
 for order in ['AB','BA']:
  m=d/(order+'.original.g.vcf');g=d/(order+'.original.vcf');r=d/(order+'.rust.vcf');rm=d/(order+'.rust.g.vcf')
  java('CombineGVCFs',ref,'-V',inputs[order[0]],'-V',inputs[order[1]],'-O',m);java('GenotypeGVCFs',ref,'-V',m,'-O',g)
  ok([MERGE,ref,inputs[order[0]],inputs[order[1]],rm],{'PATH':''});assert rows(m)==rows(rm)
  ok([EX,ref,inputs[order[0]],inputs[order[1]],r],{'PATH':''});assert rows(g)==rows(r),(name,order,rows(g),rows(r))
  assert r.read_text().startswith('##fileformat=VCFv4.2\n') and '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tA\tB\n' in r.read_text()
  ok([R/'upstream/csi-oracle-venv/bin/python','-c',"import pysam,sys;v=pysam.VariantFile(sys.argv[1]);assert list(v.header.samples)==['A','B'];r=list(v);assert len(r)==int(sys.argv[2]);assert all(len(s['AD'])==len(x.alleles) and len(s['PL'])==len(x.alleles)*(len(x.alleles)+1)//2 for x in r for s in x.samples.values())",r,len(rows(g))])
  before=snapshot(d);rr=run([EX,ref,inputs['A'],inputs['B'],r],{'PATH':''});assert rr.returncode==2 and snapshot(d)==before
  result.append(dict(order=order,merged_rows=rows(rm),final_rows=rows(r),rust_header=[l for l in r.read_text().splitlines() if l.startswith('#')]))
 assert hashes=={k:hashlib.sha256(p.read_bytes()).hexdigest() for k,p in inputs.items()}
 cases.append(dict(name=name,kind=kind,hashes=hashes,orders=result));print(name,'exact',flush=True)
manifest=json.loads((F/'prepared.json').read_text())
for name,c in manifest.items():
 d=F/name
 for n,h in c['hashes'].items():assert hashlib.sha256((d/n).read_bytes()).hexdigest()==h
 compare(name,d/'ref.fa',{s:d/(s+'.g.vcf') for s in ['A','B']},'untouched original HaplotypeCaller output')
base=F/'q20-20';D=O/'diagnostic-inputs';D.mkdir();texts={s:(base/(s+'.g.vcf')).read_text() for s in ['A','B']}
def edit(text,fn):
 out=[]
 for l in text.splitlines():
  if not l.startswith('#') and l.split('\t')[4]!='<NON_REF>':
   f=l.split('\t');v=f[9].split(':');info=dict(x.split('=',1) for x in f[7].split(';'));fn(f,v,info);f[9]=':'.join(v);f[7]=';'.join(k+'='+val for k,val in info.items());l='\t'.join(f)
  out.append(l)
 return '\n'.join(out)+'\n'
for na,nb in [(37,37),(37,38),(38,37),(38,38),(1,1)]:
 inputs={}
 for sample,n in [('A',na),('B',nb)]:
  def change(f,v,i):v[3]=str(n);v[4]=f'{n},0,80,90,100,120'
  path=D/f'n{na}-{nb}-{sample}.g.vcf';path.write_text(edit(texts[sample],change));inputs[sample]=path
 compare(f'n{na}-{nb}',base/'ref.fa',inputs,'modified diagnostic likelihoods')
# Native evidence actually spans empty, one ALT and two ALTs; no edited data substitutes for this gate.
counts=[]
for c in cases[:3]:
 rs=c['orders'][0]['final_rows'];counts.append(0 if not rs else len(rs[0].split('\t')[4].split(',')))
assert counts==[0,1,2],counts
# A low-confidence profile must not hide bad late records, malformed fields or unsupported budgets.
for name in ['unknown-info','phased','bad-GQ','bad-PL','indel','late-corruption','raw-MQ-budget','small-SB']:
 def change(f,v,i):
  if name=='unknown-info':i['Unknown']='1'
  if name=='phased':v[0]='0|1'
  if name=='bad-GQ':v[3]='99'
  if name=='bad-PL':v[4]='37,0,78'
  if name=='indel':f[4]='CA,<NON_REF>'
  if name=='raw-MQ-budget':i['RAW_MQandDP']='1000000,4'
  if name=='small-SB':v[1]='1,1,0';v[2]='2';v[5]='1,0,1,0';i['DP']='2';i['RAW_MQandDP']='7200,2'
 text=edit(texts['B'],change)
 if name=='late-corruption':text=text.rstrip()+'\nchr1\tbroken\n'
 bad=D/(name+'.g.vcf');bad.write_text(text);before=snapshot(O);rr=run([EX,base/'ref.fa',base/'A.g.vcf',bad,O/(name+'.vcf')],{'PATH':''});assert rr.returncode==2 and snapshot(O)==before,(name,rr.stderr);refusals.append(dict(case=name,error=rr.stderr.strip()))
for suffix in ['.g.vcf','.vcf.gz','.gvcf','']:
 before=snapshot(O);rr=run([EX,base/'ref.fa',base/'A.g.vcf',base/'B.g.vcf',O/('format'+suffix)],{'PATH':''});assert rr.returncode==2 and snapshot(O)==before;refusals.append(dict(case='format'+suffix,error=rr.stderr.strip()))
for suffix in ['.idx','.tbi','.csi']:
 dest=O/('side'+suffix+'.vcf');path=pathlib.Path(str(dest)+suffix);path.write_text('keep');before=snapshot(O);rr=run([EX,base/'ref.fa',base/'A.g.vcf',base/'B.g.vcf',dest],{'PATH':''});assert rr.returncode==2 and snapshot(O)==before;refusals.append(dict(case=suffix,error=rr.stderr.strip()))
# Existing high-QD case must still fail, rather than becoming an empty successful VCF.
strong=R/'tests/work/distinct-alt/distinct_alt';high={}
for sample in ['A','B']:
 def high_edit(f,v,i):v[1]='2,2,0';v[2]='4';v[5]='2,0,2,0';i['DP']='4';i['RAW_MQandDP']='14400,4'
 path=D/('high-'+sample+'.g.vcf');path.write_text(edit((strong/(sample+'.g.vcf')).read_text(),high_edit));high[sample]=path
before=snapshot(O);rr=run([EX,strong/'ref.fa',high['A'],high['B'],O/'high.vcf'],{'PATH':''});assert rr.returncode==2 and 'QD >=35' in rr.stderr and snapshot(O)==before;refusals.append(dict(case='high-QD',error=rr.stderr.strip()))
(O/'verification.json').write_text(json.dumps(dict(jar_sha256=PIN,native_manifest=manifest,cases=cases,refusals=refusals),indent=2)+'\n');print(len(cases)*2,'complete comparisons;',len(refusals),'explicit refusals; empty VCF schema and no-overwrite pass')
