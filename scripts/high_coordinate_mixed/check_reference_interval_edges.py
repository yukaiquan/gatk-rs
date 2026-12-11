"""Formal Caller differential on locked artificial reference-only interval edges."""
import argparse,hashlib,json,os,subprocess,time
from pathlib import Path
import pysam
p=argparse.ArgumentParser(description=__doc__)
for name in ('fixture','reference-bam','binary','jar','output'):p.add_argument('--'+name,type=Path,required=True)
a=p.parse_args();f=a.fixture.resolve();bam=a.reference_bam.resolve();binary=a.binary.resolve();jar=a.jar.resolve();out=a.output.resolve()
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
locks=json.loads(Path(__file__).with_name('caller-cold-sha256.json').read_text())
for name,digest in locks['inputs'].items():assert sha(f/name)==digest
assert sha(bam)=='39679a5f3f65c34b4dfd6bfb4ffd4f443b4338194f128534d5d6cc06d88034a9'
assert sha(jar)=='882e180707e0e6887885853fc486fa54098620fe9a80bdcdaaa655c7e3861365'
out.mkdir(exist_ok=False);started=time.monotonic()
r={'binary_sha256':sha(binary),'input_sha256':sha(bam),'cases':{},'commands':{},'complete':False}
def save():
 r['seconds']=time.monotonic()-started;(out/'results.json').write_text(json.dumps(r,indent=2)+'\n')
for label,start,end in [('uncovered',900,1000),('enter_coverage',1098,1104),('leave_coverage',1207,1213)]:
 case={};r['cases'][label]=case
 common=['HaplotypeCaller','-R',str(f/'ref.fa'),'-I',str(bam),'-L',f'artificialHigh:{start}-{end}','-ERC','GVCF','--create-output-variant-index','false']
 for impl,prefix,extra in [('Broad',['java','-Xmx512m','-jar',str(jar)],[]),('Rust',[str(binary)],['--rust-experimental','true','--rust-reference-only','true'])]:
  target=out/(label+'.'+impl+'.g.vcf');cmd=prefix+common+extra+['-O',str(target)];r['commands'][label+'-'+impl]=cmd
  q=subprocess.run(cmd,capture_output=True,text=True,env=os.environ|({'PATH':''} if impl=='Rust' else {}));(out/(label+'.'+impl+'.log')).write_text(q.stdout+q.stderr)
  case[impl]={'status':q.returncode,'output_exists':target.exists()};save()
  if q.returncode:
   assert not target.exists();case[impl]['error']=q.stderr;save();continue
  rows=[line for line in target.read_text().splitlines() if not line.startswith('#')];case[impl]['rows']=rows
  with pysam.VariantFile(str(target)) as v:
   assert list(v.header.samples)==['D2']
   assert list(v.header.contigs)==['artificialHigh'] and v.header.contigs['artificialHigh'].length==2000
   assert sum(1 for _ in v)==len(rows)
  cursor=start
  for row in rows:
   c=row.split('\t');assert int(c[1])==cursor and c[4]=='<NON_REF>'
   endpoint=int(c[7].removeprefix('END='));assert cursor<=endpoint<=end;cursor=endpoint+1
  assert cursor==end+1
 case['equal']=case['Rust'].get('rows')==case['Broad'].get('rows') and case['Rust']['status']==case['Broad']['status']==0
 save()
 if case['Rust']['status']==0:
  target=out/(label+'.Rust.g.vcf');before=sha(target)
  q=subprocess.run(r['commands'][label+'-Rust'],capture_output=True,text=True,env=os.environ|{'PATH':''})
  assert q.returncode and sha(target)==before;case['no_clobber']=True
r['complete']=all(c['equal'] for c in r['cases'].values());save()
print(json.dumps({k:v for k,v in r.items() if k!='commands'}));assert r['complete'],'retain first differential, do not weaken guards'
