"""Installed native merged bundle differential and atomic publication checks."""
import argparse,json,hashlib,subprocess,os,gzip,time,shutil
from pathlib import Path
import pysam
p=argparse.ArgumentParser(description=__doc__)
for n in ('fixture','case','binary','jar','output'):p.add_argument('--'+n,type=Path,required=True)
a=p.parse_args();f=a.fixture.resolve();case=a.case.resolve();binary=a.binary.resolve();jar=a.jar.resolve();o=a.output.resolve();o.mkdir(exist_ok=False);start=time.monotonic();sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest();m=json.loads((case/'results.json').read_text());lock=json.loads((f/'results.json').read_text())
for n,h in lock['input_sha256'].items():assert sha(f/n)==h
assert sha(jar)=='882e180707e0e6887885853fc486fa54098620fe9a80bdcdaaa655c7e3861365'
for sample in ('A','R'):
 for impl in ('Rust','Broad'):
  assert hashlib.sha256(gzip.decompress((case/(sample+'.'+impl+'.g.vcf.gz')).read_bytes())).hexdigest()==m['inputs'][sample+'.'+impl+'.g.vcf']
r={'commands':{},'runs':{},'comparisons':{},'queries':{},'complete':False,'binary_sha256':sha(binary)};rows=lambda text:[l for l in text.splitlines() if not l.startswith('#')]
def save():r['seconds']=time.monotonic()-start;(o/'results.json').write_text(json.dumps(r,indent=2)+'\n')
def run(n,cmd):
 q=subprocess.run(cmd,capture_output=True,text=True,env=os.environ|({'PATH':''} if cmd[0]==str(binary) else {}));r['commands'][n]=cmd;r['runs'][n]={'code':q.returncode,'error':q.stderr.strip() if q.returncode else None};(o/(n+'.log')).write_text(q.stdout+q.stderr);save();return q
for order in [('A','R'),('R','A')]:
 tag='-'.join(order)
 broad=o/(tag+'.Broad.g.vcf.gz');cmd=['java','-Xmx512m','-jar',str(jar),'CombineGVCFs','-R',str(f/'ref.fa')]+sum([['-V',str(case/(s+'.Broad.g.vcf.gz'))] for s in order],[])+['-O',str(broad)];assert run(tag+'-Broad',cmd).returncode==0;assert Path(str(broad)+'.tbi').exists()
 for transport in ('plain','CSI'):
  inputs=[]
  for s in order:
   z=case/(s+'.Rust.g.vcf.gz');text=gzip.decompress(z.read_bytes());plain=o/(s+'.Rust.g.vcf')
   if not plain.exists():plain.write_bytes(text)
   inputs.append(str(plain if transport=='plain' else z))
  dest=o/(tag+'-'+transport);cmd=[str(binary),'CombineGVCFs','-R',str(f/'ref.fa')]+sum([['-V',v] for v in inputs],[])+['-O',str(dest),'--rust-experimental','true','--rust-input-mode','rust-pair','--rust-output-bundle','CSI']
  if transport=='CSI':cmd+=['--rust-index-format','CSI','--rust-check-csi-association','true']
  assert run(tag+'-'+transport,cmd).returncode==0
  z=dest/'merged.g.vcf.gz';idx=dest/'merged.g.vcf.gz.csi';assert set(p.name for p in dest.iterdir())=={z.name,idx.name};text=gzip.decompress(z.read_bytes()).decode();expected=(case/(tag+'.Rust.g.vcf')).read_text();assert text==expected;assert rows(text)==rows(gzip.decompress(broad.read_bytes()).decode());r['comparisons'][tag+'-'+transport]={'rows':len(rows(text)),'plain_full_file_equal':True,'Broad_data_equal':True}
  tests=[]
  for lo,hi in [(400,400),(675,675),(676,1400),(1000,1000),(1475,1475),(1750,1750),(1751,1751),(400,1750)]:
   expected=[]
   for line in rows(text):
    c=line.split('\t');pos=int(c[1]);end=next((int(t[4:]) for t in c[7].split(';') if t.startswith('END=')),pos+len(c[3])-1)
    if pos<=hi and end>=lo:expected.append(line)
   with pysam.TabixFile(str(z),index=str(idx)) as t:actual=list(t.fetch('admissionSynthetic',lo-1,hi))
   assert actual==expected;tests.append([lo,hi,len(actual)])
  r['queries'][tag+'-'+transport]=tests;save()
base=r['commands']['A-R-CSI'];r['negative']={}
for label in ('existing-data','existing-index','external-sidecar','bad-input','parent-file'):
 dest=o/label;cmd=base.copy();cmd[cmd.index('-O')+1]=str(dest);protected=None
 if label.startswith('existing-'):
  dest.mkdir();protected=dest/('merged.g.vcf.gz' if label=='existing-data' else 'merged.g.vcf.gz.csi');protected.write_bytes(b'preserve')
 elif label=='external-sidecar':protected=Path(str(dest)+'.csi');protected.write_bytes(b'preserve')
 elif label=='bad-input':
  bad=o/'bad.g.vcf.gz';b=bytearray((case/'A.Rust.g.vcf.gz').read_bytes());b[-36]^=1;bad.write_bytes(b);shutil.copyfile(str(case/'A.Rust.g.vcf.gz')+'.csi',str(bad)+'.csi');cmd[cmd.index('-V')+1]=str(bad)
 elif label=='parent-file':parent=o/'not-directory';parent.write_bytes(b'preserve');dest=parent/'bundle';cmd[cmd.index('-O')+1]=str(dest)
 before=set(o.iterdir());q=run(label,cmd);assert q.returncode!=0
 if protected:assert protected.read_bytes()==b'preserve'
 if not label.startswith('existing-'):assert not dest.exists()
 assert not [p for p in o.iterdir() if p not in before and p.name!=label+'.log'];r['negative'][label]=q.stderr.strip();save()
# Two independent installed processes compete for one new atomic directory.
dest=o/'race';cmd=base.copy();cmd[cmd.index('-O')+1]=str(dest);env=os.environ|{'PATH':''};ps=[subprocess.Popen(cmd,stdout=subprocess.PIPE,stderr=subprocess.PIPE,text=True,env=env) for _ in range(2)];results=[p.communicate() for p in ps];assert sorted(p.returncode==0 for p in ps)==[False,True];assert set(p.name for p in dest.iterdir())=={'merged.g.vcf.gz','merged.g.vcf.gz.csi'};r['race_codes']=[p.returncode for p in ps];r['complete']=True;save()
