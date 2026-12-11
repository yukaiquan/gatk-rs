"""Native Combine bundles to installed Genotype bundle; independent Broad/TBI oracle."""
import argparse,json,hashlib,os,subprocess,gzip,shutil,time
from pathlib import Path
import pysam
p=argparse.ArgumentParser(description=__doc__)
for n in ('fixture','case','plain-case','binary','jar','output'):p.add_argument('--'+n,type=Path,required=True)
a=p.parse_args();f=a.fixture.resolve();case=a.case.resolve();plain=a.plain_case.resolve();binary=a.binary.resolve();jar=a.jar.resolve();o=a.output.resolve();o.mkdir(exist_ok=False);start=time.monotonic();sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest();lock=json.loads((f/'results.json').read_text())
for n,h in lock['input_sha256'].items():assert sha(f/n)==h
assert sha(jar)=='882e180707e0e6887885853fc486fa54098620fe9a80bdcdaaa655c7e3861365'
r={'commands':{},'runs':{},'comparisons':{},'queries':{},'inputs':{},'binary_sha256':sha(binary),'complete':False};rows=lambda t:[l for l in t.splitlines() if not l.startswith('#')]
def save():r['seconds']=time.monotonic()-start;(o/'results.json').write_text(json.dumps(r,indent=2)+'\n')
def run(n,cmd):
 q=subprocess.run(cmd,capture_output=True,text=True,env=os.environ|({'PATH':''} if cmd[0]==str(binary) else {}));r['commands'][n]=cmd;r['runs'][n]={'code':q.returncode,'error':q.stderr.strip() if q.returncode else None};(o/(n+'.log')).write_text(q.stdout+q.stderr);save();return q
for tag in ('A-R','R-A'):
 src=case/(tag+'-CSI')/'merged.g.vcf.gz';assert gzip.decompress(src.read_bytes())==(plain/(tag+'.Rust.g.vcf')).read_bytes();r['inputs'][tag]={'data':sha(src),'CSI':sha(Path(str(src)+'.csi'))}
 broad=o/(tag+'.Broad.vcf.gz');cmd=['java','-Xmx512m','-jar',str(jar),'GenotypeGVCFs','-R',str(f/'ref.fa'),'-V',str(case/(tag+'.Broad.g.vcf.gz')),'-O',str(broad)];assert run(tag+'-Broad',cmd).returncode==0;assert Path(str(broad)+'.tbi').exists()
 base=[str(binary),'GenotypeGVCFs','-R',str(f/'ref.fa'),'-V',str(src),'--rust-experimental','true','--rust-input-mode','rust-pair','--rust-index-format','CSI','--rust-check-csi-association','true']
 normal=o/(tag+'.Rust.vcf');assert run(tag+'-plain',base+['-O',str(normal),'--create-output-variant-index','false']).returncode==0
 dest=o/(tag+'-bundle');cmd=base+['-O',str(dest),'--rust-output-bundle','CSI'];assert run(tag+'-bundle',cmd).returncode==0
 z=dest/'final.vcf.gz';idx=dest/'final.vcf.gz.csi';assert set(p.name for p in dest.iterdir())=={z.name,idx.name};text=gzip.decompress(z.read_bytes()).decode();assert text==normal.read_text();assert rows(text)==rows(gzip.decompress(broad.read_bytes()).decode())==rows((plain/(tag+'.Rust.vcf')).read_text());assert len(rows(text))==2
 tests=[]
 for lo,hi in [(674,674),(675,675),(676,1474),(1475,1475),(1476,1476),(400,1750)]:
  expected=[l for l in rows(text) if lo<=int(l.split('\t')[1])<=hi]
  with pysam.TabixFile(str(z),index=str(idx)) as t:actual=list(t.fetch('admissionSynthetic',lo-1,hi))
  assert actual==expected
  with pysam.TabixFile(str(broad)) as t:assert list(t.fetch('admissionSynthetic',lo-1,hi))==expected
  tests.append([lo,hi,len(actual)])
 r['queries'][tag]=tests;r['comparisons'][tag]={'records':2,'Rust_plain_full_file_equal':True,'Broad_data_equal':True};save()
base=r['commands']['A-R-bundle'];r['negative']={}
for label in ('data-exists','index-exists','sidecar-exists','corrupt','wrong-index'):
 dest=o/label;cmd=base.copy();cmd[cmd.index('-O')+1]=str(dest);protected=None
 if label in ('data-exists','index-exists'):
  dest.mkdir();protected=dest/('final.vcf.gz' if label=='data-exists' else 'final.vcf.gz.csi');protected.write_bytes(b'preserve')
 elif label=='sidecar-exists':protected=Path(str(dest)+'.csi');protected.write_bytes(b'preserve')
 else:
  src=case/'A-R-CSI/merged.g.vcf.gz';z=o/(label+'.g.vcf.gz');b=bytearray(src.read_bytes())
  if label=='corrupt':b[-36]^=1
  z.write_bytes(b);idx=Path(str(z)+'.csi');shutil.copyfile(str(src)+'.csi',idx)
  if label=='wrong-index':idx.write_bytes(b'invalid CSI')
  cmd[cmd.index('-V')+1]=str(z)
 before=set(o.iterdir());q=run(label,cmd);assert q.returncode!=0
 if protected:assert protected.read_bytes()==b'preserve'
 if label not in ('data-exists','index-exists'):assert not dest.exists()
 assert not [p for p in o.iterdir() if p not in before and p.name!=label+'.log'];r['negative'][label]=q.stderr.strip();save()
dest=o/'race';cmd=base.copy();cmd[cmd.index('-O')+1]=str(dest);ps=[subprocess.Popen(cmd,stdout=subprocess.PIPE,stderr=subprocess.PIPE,text=True,env=os.environ|{'PATH':''}) for _ in range(2)];[p.communicate() for p in ps];assert sorted(p.returncode==0 for p in ps)==[False,True];assert set(p.name for p in dest.iterdir())=={'final.vcf.gz','final.vcf.gz.csi'};r['race_codes']=[p.returncode for p in ps];r['complete']=True;save()
