#!/usr/bin/env python3
"""Explicitly modified multi-site diagnostics: no-call/retention and source arrival ties."""
import argparse,hashlib,json,pathlib,subprocess
R=pathlib.Path(__file__).resolve().parents[1];p=argparse.ArgumentParser();p.add_argument('--prepared',type=pathlib.Path,required=True);p.add_argument('--out',type=pathlib.Path,required=True);a=p.parse_args();F=a.prepared.resolve();O=a.out.resolve();O.mkdir(parents=True,exist_ok=False)
J=R/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar';assert hashlib.sha256(J.read_bytes()).hexdigest()=='882e180707e0e6887885853fc486fa54098620fe9a80bdcdaaa655c7e3861365';EX=R/'target/debug/examples/native_many_joint_dev'
def rows(p):return [l for l in p.read_text().splitlines() if not l.startswith('#')]
def ok(cmd,env=None):
 r=subprocess.run(list(map(str,cmd)),capture_output=True,text=True,timeout=120,env=env);assert r.returncode==0,(cmd,r.stderr[-3000:])
def java(tool,ref,*args):ok(['java','-XX:-UsePerfData','-Xmx512m','-jar',J,tool,'-R',ref,*args])
reports=[]
for name,na,nb in [('skip',1,1),('retain-one',37,38),('retain-both',38,38),('arrival-tie',None,None)]:
 d=O/name;d.mkdir();base=F/('mixed_five' if name!='arrival-tie' else 'reordered_five');ref=base/'ref.fa'
 for sample,n in [('A',na),('B',nb)]:
  ls=[]
  for l in (base/(sample+'.g.vcf')).read_text().splitlines():
   if n is not None and not l.startswith('#') and l.split('\t')[1]=='951':
    f=l.split('\t');v=f[9].split(':');v[3]=str(n);v[4]=f'{n},0,80,90,100,120';f[9]=':'.join(v);l='\t'.join(f)
   ls.append(l)
  (d/(sample+'.g.vcf')).write_text('\n'.join(ls)+'\n')
 if name=='arrival-tie':
  # Force equal record starts without changing variant sample fields; these are diagnostics,
  # never described as unmodified HaplotypeCaller sources.
  bdata=[l.split('\t') for l in rows(d/'B.g.vcf')];bs={int(f[1]):f for f in bdata if f[4]!='<NON_REF>'};ls=[l for l in (d/'B.g.vcf').read_text().splitlines() if l.startswith('#')]
  for l in rows(d/'A.g.vcf'):
   f=l.split('\t');pos=int(f[1])
   if f[4]!='<NON_REF>':
    if pos in bs:f=bs[pos]
    else:
     v=next(x for x in bdata if x[4]=='<NON_REF>' and int(x[1])<=pos<=int(x[7].split('=')[1] if x[7].startswith('END=') else x[1])).copy();v[1]=str(pos);v[3]=f[3];v[7]='END='+str(pos);f=v
   ls.append('\t'.join(f))
  (d/'B.g.vcf').write_text('\n'.join(ls)+'\n')
 result=[]
 for order in ['AB','BA']:
  m=d/(order+'.original.g.vcf');g=d/(order+'.original.vcf');rm=d/(order+'.merged.vcf');r=d/(order+'.rust.vcf')
  java('CombineGVCFs',ref,'-V',d/(order[0]+'.g.vcf'),'-V',d/(order[1]+'.g.vcf'),'-O',m);java('GenotypeGVCFs',ref,'-V',m,'-O',g)
  for mode,dest in [('merge',rm),('joint',r)]:ok([EX,mode,ref,d/(order[0]+'.g.vcf'),d/(order[1]+'.g.vcf'),dest],{'PATH':''})
  assert rows(rm)==rows(m),(name,order,'merge');assert rows(r)==rows(g),(name,order,'final',rows(r),rows(g))
  qds={int(l.split('\t')[1]):dict(t.split('=',1) for t in l.split('\t')[7].split(';'))['QD'] for l in rows(r)}
  if name!='arrival-tie':assert [qds[k] for k in [451,1201,1451]]==['25.36','28.73','30.97']
  if name=='skip':assert 951 not in qds and len(rows(r))==4
  if name.startswith('retain-'):
   called=next(l for l in rows(r) if l.split('\t')[1]=='951');assert len(called.split('\t')[4].split(','))==(1 if name=='retain-one' else 2)
  result.append(dict(order=order,intermediate_sha256=hashlib.sha256(('\n'.join(rows(rm))+'\n').encode()).hexdigest(),final_rows=rows(r)))
 if name=='arrival-tie':assert result[0]['final_rows'][0].split('\t')[4]!=result[1]['final_rows'][0].split('\t')[4]
 reports.append(dict(case=name,kind='modified diagnostic source copies',results=result));print(name,'full rows exact; stream intact',flush=True)
(O/'verification.json').write_text(json.dumps(reports,indent=2)+'\n')
