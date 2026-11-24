#!/usr/bin/env python3
"""Untouched high-QD ALT trimming, sample exchange, pooled SB and projected QD depth."""
import argparse,hashlib,json,pathlib,subprocess
R=pathlib.Path(__file__).resolve().parents[1];p=argparse.ArgumentParser();p.add_argument('--prepared',required=True,type=pathlib.Path);p.add_argument('--out',required=True,type=pathlib.Path);a=p.parse_args();F=a.prepared.resolve();O=a.out.resolve();O.mkdir(parents=True,exist_ok=False)
J=R/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar';PIN='882e180707e0e6887885853fc486fa54098620fe9a80bdcdaaa655c7e3861365';assert hashlib.sha256(J.read_bytes()).hexdigest()==PIN
EX=R/'target/debug/examples/native_many_joint_dev';manifest=json.loads((F/'prepared.json').read_text());reports=[];refusals=[]
def run(cmd,env=None):return subprocess.run(list(map(str,cmd)),capture_output=True,text=True,timeout=120,env=env)
def ok(cmd,env=None):
 r=run(cmd,env);assert r.returncode==0,(cmd,r.stderr[-3500:]);return r.stdout
def rows(p):return [l for l in p.read_text().splitlines() if not l.startswith('#')]
def java(tool,d,*args):ok(['java','-XX:-UsePerfData','-Xmx512m','-jar',J,tool,'-R',d/'ref.fa',*args])
def snap():return {str(p):p.read_bytes() for p in O.rglob('*') if p.is_file()}
def reject(name,d,pa,pb,dest=None,expected=None):
 dest=dest or O/(name+'.vcf');before=snap();r=run([EX,'joint',d/'ref.fa',pa,pb,dest],{'PATH':''});assert r.returncode==2 and snap()==before,(name,r.returncode,r.stderr);assert expected is None or expected in r.stderr,(name,r.stderr);refusals.append(dict(case=name,error=r.stderr.strip()))
for name,c in manifest.items():
 d=F/name;out=O/name;out.mkdir();results=[]
 for n,h in c['hashes'].items():assert hashlib.sha256((d/n).read_bytes()).hexdigest()==h
 # Independent BAM check verifies quality/allele counts, rather than trusting generator labels.
 observed=json.loads(ok([R/'upstream/csi-oracle-venv/bin/python','-c',"import pysam,json,sys;out={};\nfor path in sys.argv[1:]:\n rs=list(pysam.AlignmentFile(path));out[path]=[{'pos':p,'bases':{b:sum(r.query_sequence[p-1-r.reference_start]==b for r in rs if r.reference_start<=p-1<r.reference_end) for b in 'ACGT'},'qualities':sorted(set(r.query_qualities[p-1-r.reference_start] for r in rs if r.reference_start<=p-1<r.reference_end)),'mapq':sorted(set(r.mapping_quality for r in rs if r.reference_start<=p-1<r.reference_end))} for p in [451,701,951,1201,1451]]\nprint(json.dumps(out))",d/'A.bam',d/'B.bam']))
 seq=''.join((d/'ref.fa').read_text().splitlines()[1:])
 for sample in ['A','B']:
  for site,kind in zip(observed[str(d/(sample+'.bam'))],c['profiles']):
   ref=seq[site['pos']-1];counts=sorted(v for v in site['bases'].values() if v)
   if kind=='trim-high':
    weak=sample!=name[-1];assert counts==([2,2] if weak else [2,22]);assert site['qualities']==([20,40] if weak else [80]);assert site['mapq']==([60] if weak else [80])
   if kind.startswith('high'):
    assert site['qualities']==[80] and site['mapq']==[80]
    assert counts==([24] if kind=='high-single' and sample=='B' else [2,22])
   if kind=='low-distinct':assert counts==[2,2] and site['qualities']==[20,40] and site['mapq']==[60]
 for order in ['AB','BA']:
  m=out/(order+'.original.g.vcf');g=out/(order+'.original.vcf');rm=out/(order+'.merged.vcf');r=out/(order+'.rust.vcf')
  java('CombineGVCFs',d,'-V',d/(order[0]+'.g.vcf'),'-V',d/(order[1]+'.g.vcf'),'-O',m);java('GenotypeGVCFs',d,'-V',m,'-O',g)
  for mode,dest in [('merge',rm),('joint',r)]:ok([EX,mode,d/'ref.fa',d/(order[0]+'.g.vcf'),d/(order[1]+'.g.vcf'),dest],{'PATH':''})
  assert rows(rm)==rows(m),(name,order,'merge');assert rows(r)==rows(g),(name,order,'joint',rows(r),rows(g))
  java('GenotypeGVCFs',d,'-V',rm,'-O',out/(order+'.java-on-rust.vcf'));assert rows(out/(order+'.java-on-rust.vcf'))==rows(g)
  ok([R/'upstream/csi-oracle-venv/bin/python','-c',"import pysam,sys;v=pysam.VariantFile(sys.argv[1]);assert list(v.header.samples)==['A','B'];rs=list(v);assert len(rs)==4;\nfor r in rs:\n assert len(r.info['AC'])==len(r.alts)\n for s in r.samples.values():assert len(s['AD'])==len(r.alleles) and len(s['PL'])==len(r.alleles)*(len(r.alleles)+1)//2",r])
  data={int(l.split('\t')[1]):l.split('\t') for l in rows(r)};high=[]
  for k,kind in enumerate(c['profiles']):
   pos=451+250*k
   if kind=='low-distinct':assert pos not in data;continue
   f=data[pos];info=dict(t.split('=',1) for t in f[7].split(';'))
   if kind.startswith('high') or kind=='trim-high':
    high.append(info['QD']);depth=24 if kind in ['high-single','trim-high'] else 48;assert float(f[5])/depth>35
   if kind=='high-distinct':assert len(f[4].split(','))==2 and info['AC']=='1,1'
  assert high==['25.36','28.73','30.97']
  # A wrong INFO/DP denominator would make this raw QD <35 and fail to consume a draw.
  f=data[701];info=dict(t.split('=',1) for t in f[7].split(';'));assert len(f[4].split(','))==1
  strong_index=0 if name.endswith('A') else 1;ss=[dict(zip(f[8].split(':'),v.split(':'))) for v in f[9:]]
  assert ss[strong_index]['GT']=='0/1' and ss[strong_index]['AD']=='2,22' and ss[strong_index]['DP']=='24'
  assert ss[1-strong_index]['GT']=='0/0' and ss[1-strong_index]['AD']=='2,0' and ss[1-strong_index]['DP']=='4'
  assert float(f[5])/24>35>float(f[5])/int(info['DP'])
  assert info['FS']=='17.993' and info['SOR']=='6.439' and info['QD']=='28.73'
  merged701=next(l.split('\t') for l in rows(rm) if l.split('\t')[1]=='701')
  sb=[dict(zip(merged701[8].split(':'),v.split(':')))['SB'] for v in merged701[9:]]
  assert sb[strong_index]=='2,0,22,0' and sb[1-strong_index]=='0,2,2,0'

  reject(name+'-'+order+'-existing',d,d/'A.g.vcf',d/'B.g.vcf',r,'exists')
  results.append(dict(order=order,intermediate_rows=rows(rm),final_rows=rows(r),high_qd_sequence=high))
 for n,h in c['hashes'].items():assert hashlib.sha256((d/n).read_bytes()).hexdigest()==h
 reports.append(dict(case=name,profiles=c['profiles'],hashes=c['hashes'],bam_observed=observed,results=results));print(name,'full native rows exact, native no-call skips RNG',flush=True)
# Negative copies deliberately distinguish unsupported semantics from valid no-call.
d=F/'trim_strong_A';bad=O/'negative';bad.mkdir()
for name in ['bad-sb','phased-trim','late-depth','bad-nocall','zero-nocall','late-corruption']:
 paths=[]
 for sample in ['A','B']:
  ls=[]
  for l in (d/(sample+'.g.vcf')).read_text().splitlines():
   if not l.startswith('#') and l.split('\t')[4]!='<NON_REF>':
    f=l.split('\t');pos=int(f[1]);v=f[9].split(':');info=dict(x.split('=',1) for x in f[7].split(';'))
    if name=='bad-sb' and pos==701:v[5]='0,0,0,0'
    if name=='phased-trim' and pos==701:v[0]='0|1'
    if name=='late-depth' and pos==1451 and sample=='A':v[1]='100,101,0';v[2]='201';v[5]='100,0,101,0';info['DP']='201';info['RAW_MQandDP']='723600,201'
    if name=='bad-nocall' and pos==1201:info['Unknown']='1'
    if name=='zero-nocall' and pos==1201:v[1]='0,0,0';v[2]='0';v[5]='0,0,0,0';info['DP']='0';info['RAW_MQandDP']='0,0'
    f[9]=':'.join(v);f[7]=';'.join(k+'='+value for k,value in info.items());l='\t'.join(f)
   ls.append(l)
  if name=='late-corruption':ls.append('chr1\tbroken')
  path=bad/(name+'-'+sample+'.g.vcf');path.write_text('\n'.join(ls)+'\n');paths.append(path)
 reject(name,d,*paths,expected='bounded sample depth' if name=='late-depth' else None)
for suffix in ['.g.vcf','.vcf.gz','.gvcf','']:
 reject('suffix'+suffix,d,d/'A.g.vcf',d/'B.g.vcf',O/('output'+suffix))
for suffix in ['.idx','.tbi','.csi']:
 dest=O/('side'+suffix+'.vcf');pathlib.Path(str(dest)+suffix).write_text('keep');reject('sidecar'+suffix,d,d/'A.g.vcf',d/'B.g.vcf',dest)
(O/'verification.json').write_text(json.dumps(dict(jar_sha256=PIN,cases=reports,refusals=refusals),indent=2)+'\n');print('PASS 4 native complete comparisons;',len(refusals),'guards')
