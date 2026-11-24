#!/usr/bin/env python3
"""Three-sample Rust merge and joint pipeline against independent original commands."""
import argparse,hashlib,itertools,json,pathlib,subprocess
R=pathlib.Path(__file__).resolve().parents[1];p=argparse.ArgumentParser();p.add_argument('--prepared',type=pathlib.Path,required=True);p.add_argument('--out',type=pathlib.Path,required=True);a=p.parse_args();F=a.prepared.resolve();O=a.out.resolve();O.mkdir(parents=True,exist_ok=False)
J=R/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar';PIN='882e180707e0e6887885853fc486fa54098620fe9a80bdcdaaa655c7e3861365';assert hashlib.sha256(J.read_bytes()).hexdigest()==PIN
EX=R/'target/debug/examples/native_three_joint_dev';MERGE=R/'target/debug/examples/native_three_merge_dev';manifest=json.loads((F/'prepared.json').read_text());reports=[];refusals=[]
def run(cmd,env=None):return subprocess.run(list(map(str,cmd)),capture_output=True,text=True,timeout=120,env=env)
def ok(cmd,env=None):
 r=run(cmd,env);assert r.returncode==0,(cmd,r.stderr[-3000:]);return r.stdout
def rows(p):return [l for l in p.read_text().splitlines() if not l.startswith('#')]
def snap():return {str(p):p.read_bytes() for p in O.rglob('*') if p.is_file()}
def reject(name,args,ex=EX,expected=None):
 before=snap();r=run([ex,*args],{'PATH':''});assert r.returncode==2 and snap()==before,(name,r.returncode,r.stderr);assert expected is None or expected in r.stderr,(name,r.stderr);refusals.append(dict(case=name,error=r.stderr.strip()))
def java(tool,d,*args):ok(['java','-XX:-UsePerfData','-Xmx512m','-jar',J,tool,'-R',d/'ref.fa',*args])
for name in ['single','same_alt','different_alt']:
 d=F/name;c=manifest[name];out=O/name;out.mkdir();results=[]
 for n,h in c['hashes'].items():assert hashlib.sha256((d/n).read_bytes()).hexdigest()==h
 for order in itertools.permutations('ABC'):
  key=''.join(order);inputs=[d/(s+'.g.vcf') for s in order];m=out/(key+'.original.g.vcf');g=out/(key+'.original.vcf');rm=out/(key+'.rust.vcf');jg=out/(key+'.java-on-rust.vcf')
  opts=[v for path in inputs for v in ['-V',path]];java('CombineGVCFs',d,*opts,'-O',m);java('GenotypeGVCFs',d,'-V',m,'-O',g)
  header=next(l for l in m.read_text().splitlines() if l.startswith('#CHROM'));assert header.split('\t')[9:]==['A','B','C']
  assert len(rows(g))==1;f=rows(g)[0].split('\t');info=dict(x.split('=',1) for x in f[7].split(';'));assert info['AN']=='6' and info['DP']=='58';assert f[11].split(':')[0]=='0/0'
  result=dict(order=key,original_intermediate_rows=rows(m),java_final_rows=rows(g))
  if name=='different_alt':
   reject(name+key,[d/'ref.fa',*inputs,rm],expected='different ALT');result['rust']='explicitly rejected; native original diagnostic only'
  else:
   ok([MERGE,d/'ref.fa',*inputs,rm],{'PATH':''});assert rows(rm)==rows(m),(name,key,'merge');assert next(l for l in rm.read_text().splitlines() if l.startswith('#CHROM'))==header
   java('GenotypeGVCFs',d,'-V',rm,'-O',jg);assert rows(jg)==rows(g),(name,key,'downstream')
   final=out/(key+'.joint.vcf');ok([EX,d/'ref.fa',*inputs,final],{'PATH':''});assert rows(final)==rows(g),(name,key,'Rust final',rows(final),rows(g));result['rust_final_rows']=rows(final)
   reject(name+key+'-existing',[d/'ref.fa',*inputs,rm],expected='exists')
   ok([R/'upstream/csi-oracle-venv/bin/python','-c',"import pysam,sys;v=pysam.VariantFile(sys.argv[1]);assert list(v.header.samples)==['A','B','C'];rs=list(v);assert len(rs)==55;site=next(r for r in rs if r.pos==451);assert site.samples['C']['DP']==14 and site.samples['C']['MIN_DP']==14;assert len(site.samples['C']['PL'])==6",rm])
   result['rust']='complete Rust merge/joint and Java downstream rows exact'
  results.append(result)
 for n,h in c['hashes'].items():assert hashlib.sha256((d/n).read_bytes()).hexdigest()==h
 reports.append(dict(case=name,source='untouched original HaplotypeCaller',hashes=c['hashes'],results=results));print(name,'six permutations complete',flush=True)
d=F/'same_alt';base=[d/'ref.fa',d/'A.g.vcf',d/'B.g.vcf',d/'C.g.vcf'];bad=O/'negative';bad.mkdir()
for name in ['late-corrupt','duplicate','gap','wrong-end']:
 ls=(d/'C.g.vcf').read_text().splitlines()
 if name=='late-corrupt':ls.append('chr1\tbroken')
 if name=='duplicate':ls.append(next(l for l in ls if not l.startswith('#')))
 if name=='gap':ls=[l for l in ls if l.startswith('#') or l!=next(x for x in ls if not x.startswith('#'))]
 if name=='wrong-end':ls[-1]=ls[-1].replace('END=610','END=609')
 path=bad/(name+'.g.vcf');path.write_text('\n'.join(ls)+'\n');reject(name,base[:3]+[path,O/(name+'.vcf')])
# Three concrete contributors are outside this slice, even if all use the same ALT.
path=bad/'third-alt.g.vcf';path.write_text('\n'.join(l[:-1]+'C' if l.startswith('#CHROM') else l for l in (d/'A.g.vcf').read_text().splitlines())+'\n');reject('no-reference-sample',base[:3]+[path,O/'all-alt.vcf'],expected='reference-only sample')
# Isolated modified diagnostics; low/high inference must fail without output.
for name,pl,gq,expected in [('low-confidence','1,0,80,90,100,120','1','low-confidence'),('high-qd','1999,0,1999,2000,2000,4000','99','QD >=35')]:
 d0=F/'single';ls=[]
 for l in (d0/'A.g.vcf').read_text().splitlines():
  if not l.startswith('#') and l.split('\t')[4]!='<NON_REF>':
   f=l.split('\t');v=f[9].split(':');v[3]=gq;v[4]=pl;f[9]=':'.join(v);l='\t'.join(f)
  ls.append(l)
 path=bad/(name+'.g.vcf');path.write_text('\n'.join(ls)+'\n');reject(name,[d0/'ref.fa',path,d0/'B.g.vcf',d0/'C.g.vcf',O/(name+'.vcf')],expected=expected)
reject('duplicate-sample',base[:3]+[d/'A.g.vcf',O/'dup.vcf'])
for suffix in ['.g.vcf','.gvcf','.vcf.gz','']:reject('suffix'+suffix,base+[O/('bad'+suffix)])
for side in ['.idx','.tbi','.csi']:
 dest=O/('side'+side+'.vcf');pathlib.Path(str(dest)+side).write_text('keep');reject('sidecar'+side,base+[dest])
reject('missing-parent',base+[O/'missing'/'result.vcf'])
reject('two-samples',base[:3]+[O/'two.vcf'])
reject('four-samples',base+[d/'C.g.vcf',O/'four.vcf'])
for profile in ['snp','insertion','deletion','deletion-snp']:reject('old-profile-'+profile,[profile,*base,O/(profile+'.vcf')],ex=R/'target/debug/examples/native_joint_profiles_dev',expected='usage:')
(O/'verification.json').write_text(json.dumps(dict(jar_sha256=PIN,cases=reports,refusals=refusals,scope='strict three-sample biallelic SNP Rust merge/joint; different ALT refused'),indent=2)+'\n');print('PASS 12 native Rust merge/joint comparisons; 6 original distinct-ALT diagnostics;',len(refusals),'protections')
