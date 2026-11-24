#!/usr/bin/env python3
"""Native and explicitly modified diagnostic trimming, full original row parity."""
import pathlib,subprocess,json,hashlib,argparse
R=pathlib.Path(__file__).resolve().parents[1];p=argparse.ArgumentParser();p.add_argument('--prepared',required=True,type=pathlib.Path);p.add_argument('--out',required=True,type=pathlib.Path);a=p.parse_args();O=a.out.resolve();O.mkdir(parents=True,exist_ok=False);F=a.prepared.resolve()
J=R/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar';PIN='882e180707e0e6887885853fc486fa54098620fe9a80bdcdaaa655c7e3861365';assert hashlib.sha256(J.read_bytes()).hexdigest()==PIN
EX=R/'target/debug/examples/native_distinct_joint_dev';MERGE=R/'target/debug/examples/native_distinct_merge_dev';cases=[]
def ok(cmd,env=None):
 r=subprocess.run(list(map(str,cmd)),env=env,capture_output=True,text=True,timeout=120);assert r.returncode==0,(cmd,r.stderr[-3000:]);return r.stdout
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
  ok([R/'upstream/csi-oracle-venv/bin/python','-c',"import pysam,sys;v=pysam.VariantFile(sys.argv[1]);r=list(v);assert len(r)==1;n=len(r[0].alleles);assert all(len(s['AD'])==n and len(s['PL'])==n*(n+1)//2 for s in r[0].samples.values())",r])
  before=snapshot(d);rr=subprocess.run(list(map(str,[EX,ref,inputs['A'],inputs['B'],r])),env={'PATH':''},capture_output=True);assert rr.returncode==2 and snapshot(d)==before
  result.append(dict(order=order,merged_rows=rows(rm),final_rows=rows(r)))
 assert hashes=={k:hashlib.sha256(p.read_bytes()).hexdigest() for k,p in inputs.items()}
 cases.append(dict(name=name,kind=kind,hashes=hashes,orders=result));print(name,'exact',flush=True)
manifest=json.loads((F/'prepared.json').read_text())
for name,c in manifest.items():
 d=F/name
 for n,h in c['hashes'].items():assert hashlib.sha256((d/n).read_bytes()).hexdigest()==h
 compare(name,d/'ref.fa',{s:d/(s+'.g.vcf') for s in ['A','B']},'untouched original HaplotypeCaller output')
base=R/'tests/work/distinct-alt/distinct_alt';D=O/'diagnostic-inputs';D.mkdir();texts={s:(base/(s+'.g.vcf')).read_text() for s in ['A','B']}
for weak in ['A','B']:
 for n in [37,38]:
  inputs={}
  for sample in ['A','B']:
   lines=[]
   for l in texts[sample].splitlines():
    if not l.startswith('#') and l.split('\t')[4]!='<NON_REF>':
     f=l.split('\t');v=f[9].split(':');v[-1]='12,0,12,0' if sample=='A' else '0,12,12,0'
     if sample==weak:v[3]=str(n);v[4]=f'{n},0,80,90,100,120'
     f[9]=':'.join(v);l='\t'.join(f)
    lines.append(l)
   path=D/(f'weak{weak}-n{n}-{sample}.g.vcf');path.write_text('\n'.join(lines)+'\n');inputs[sample]=path
  compare(f'weak{weak}-n{n}',base/'ref.fa',inputs,'modified diagnostic source likelihoods and SB')
  if weak=='B' and n==37:
   arows=rows(inputs['A']);bvariant=next(l for l in rows(inputs['B']) if l.split('\t')[4]!='<NON_REF>');headers=[l for l in inputs['B'].read_text().splitlines() if l.startswith('#')]
   equal=D/'equal-B.g.vcf';equal.write_text('\n'.join(headers+[bvariant if l.split('\t')[4]!='<NON_REF>' else l for l in arows])+'\n')
   compare('equal-trim',base/'ref.fa',{'A':inputs['A'],'B':equal},'modified diagnostic identical block partition')
# Exact observed n37/n38 anti-regression: keep all qualifying SB, but exclude projected hom-ref from QD.
for weak in ['A','B']:
 observed=[]
 for n in [37,38]:
  row=next(c for c in cases if c['name']==f'weak{weak}-n{n}')['orders'][0]['final_rows'][0];f=row.split('\t');i=dict(t.split('=',1) for t in f[7].split(';'));assert len(f[4].split(','))==(1 if n==37 else 2);observed.append(i)
 assert observed[0]['FS']==observed[1]['FS']=='41.100'
 assert observed[0]['SOR']==observed[1]['SOR']=='6.439'
 assert observed[0]['QD']=='20.27' and observed[1]['QD']=='10.16'
assert any(len(c['orders'][0]['final_rows'][0].split('\t')[4].split(','))==1 for c in cases if c['kind'].startswith('untouched'))
(O/'verification.json').write_text(json.dumps(dict(jar_sha256=PIN,native_manifest=manifest,cases=cases),indent=2)+'\n');print(len(cases)*2,'full merge/final comparisons pass')
