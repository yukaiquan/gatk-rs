"""Cold installed native Caller→Combine→Genotype; synthetic fixture only."""
import argparse, gzip, hashlib, json, os, shutil, subprocess, time
from pathlib import Path
import pysam
p=argparse.ArgumentParser(description=__doc__)
for n in ('fixture','plain-case','binary','jar','output'): p.add_argument('--'+n,type=Path,required=True)
a=p.parse_args(); f=a.fixture.resolve(); old=a.plain_case.resolve(); binary=a.binary.resolve(); jar=a.jar.resolve(); out=a.output.resolve()
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
lock=json.loads((f/'results.json').read_text()); previous=json.loads((old/'results.json').read_text())
for n,h in lock['input_sha256'].items(): assert sha(f/n)==h,n
assert sha(old/'reference.bam')==previous['reference_bam_sha256']
assert sha(jar)=='882e180707e0e6887885853fc486fa54098620fe9a80bdcdaaa655c7e3861365'
out.mkdir(exist_ok=False); start=time.monotonic(); r={'commands':{},'runs':{},'comparisons':{},'queries':{},'negative':{},'complete':False,'binary_sha256':sha(binary),'inputs':lock['input_sha256']|{'reference.bam':sha(old/'reference.bam')}}
def save():
 r['seconds']=time.monotonic()-start;(out/'results.json').write_text(json.dumps(r,indent=2)+'\n')
def run(n,cmd):
 q=subprocess.run(cmd,text=True,capture_output=True,env=os.environ|({'PATH':''} if cmd[0]==str(binary) else {}));r['commands'][n]=cmd;r['runs'][n]={'code':q.returncode,'error':q.stderr.strip() if q.returncode else None};(out/(n+'.log')).write_text(q.stdout+q.stderr);save();return q
rows=lambda t:[l for l in t.splitlines() if not l.startswith('#')]
def check(n,z,broad,plain):
 text=gzip.decompress(z.read_bytes()).decode();assert text==plain.read_text();assert rows(text)==rows(gzip.decompress(broad.read_bytes()).decode())
 assert z.read_bytes()[-28:]==bytes.fromhex('1f8b08040000000000ff0600424302001b0003000000000000000000')
 tests=[]
 for lo,hi in [(399,399),(400,400),(675,675),(676,1400),(1000,1000),(1475,1475),(1750,1750),(1751,1751),(400,1750)]:
  expected=[]
  for l in rows(text):
   c=l.split('\t');pos=int(c[1]);end=next((int(v[4:]) for v in c[7].split(';') if v.startswith('END=')),pos+len(c[3])-1)
   if pos<=hi and end>=lo:expected.append(l)
  with pysam.TabixFile(str(z),index=str(z)+'.csi') as t:actual=list(t.fetch('admissionSynthetic',lo-1,hi))
  with pysam.TabixFile(str(broad)) as t:oracle=list(t.fetch('admissionSynthetic',lo-1,hi))
  assert actual==expected==oracle,(n,lo,hi);tests.append([lo,hi,len(actual)])
 r['queries'][n]=tests;r['comparisons'][n]={'rows':len(rows(text)),'Rust_plain_full_file_equal':True,'fresh_Broad_data_equal':True};save()
java=['java','-Xmx512m','-jar',str(jar)];ref=['-R',str(f/'ref.fa')];native={};broad={}
for s,bam in [('A',f/'reads.bam'),('R',old/'reference.bam')]:
 common=['HaplotypeCaller']+ref+['-I',str(bam),'-L','admissionSynthetic:400-1750','-ERC','GVCF']
 b=out/(s+'.Broad.g.vcf.gz');assert run(s+'-Broad',java+common+['-O',str(b)]).returncode==0
 base=[str(binary)]+common+['--rust-experimental','true']+(['--rust-reference-only','true'] if s=='R' else [])
 plain=out/(s+'.Rust.g.vcf');assert run(s+'-plain',base+['-O',str(plain),'--create-output-variant-index','false']).returncode==0
 assert plain.read_bytes()==(old/(s+'.Rust.g.vcf')).read_bytes()
 dest=out/(s+'-native');assert run(s+'-native',base+['-O',str(dest),'--rust-output-bundle','CSI']).returncode==0
 native[s]=dest/'sample.g.vcf.gz';broad[s]=b;check(s+'-Caller',native[s],b,plain)
for order in [('A','R'),('R','A')]:
 tag='-'.join(order);bm=out/(tag+'.Broad.g.vcf.gz')
 assert run(tag+'-Broad-Combine',java+['CombineGVCFs']+ref+sum([['-V',str(broad[s])] for s in order],[])+['-O',str(bm)]).returncode==0
 base=[str(binary),'CombineGVCFs']+ref+sum([['-V',str(native[s])] for s in order],[])+['--rust-experimental','true','--rust-input-mode','rust-pair','--rust-index-format','CSI','--rust-check-csi-association','true']
 dest=out/(tag+'-merge');assert run(tag+'-Combine',base+['-O',str(dest),'--rust-output-bundle','CSI']).returncode==0
 merged=dest/'merged.g.vcf.gz';check(tag+'-Combine',merged,bm,old/(tag+'.Rust.g.vcf'))
 bf=out/(tag+'.Broad.vcf.gz');assert run(tag+'-Broad-Genotype',java+['GenotypeGVCFs']+ref+['-V',str(bm),'-O',str(bf)]).returncode==0
 base=[str(binary),'GenotypeGVCFs']+ref+['-V',str(merged),'--rust-experimental','true','--rust-input-mode','rust-pair','--rust-index-format','CSI','--rust-check-csi-association','true']
 dest=out/(tag+'-final');assert run(tag+'-Genotype',base+['-O',str(dest),'--rust-output-bundle','CSI']).returncode==0
 check(tag+'-Genotype',dest/'final.vcf.gz',bf,old/(tag+'.Rust.vcf'))
# New Caller routing guards and existing downstream corruption/no-clobber protections.
for label in ('existing-data','existing-index','sidecar','bad-bam','bad-format','conflicting-options','overlapping-padding','unsupported-insertion','default'):
 cmd=r['commands']['A-native'].copy();dest=out/label;cmd[cmd.index('-O')+1]=str(dest);protected=None
 if label.startswith('existing-'):
  dest.mkdir();protected=dest/('sample.g.vcf.gz' if label=='existing-data' else 'sample.g.vcf.gz.csi');protected.write_bytes(b'preserve')
 elif label=='sidecar':protected=Path(str(dest)+'.csi');protected.write_bytes(b'preserve')
 elif label=='bad-bam':
  bad=out/'bad.bam';bad.write_bytes(b'bad');cmd[cmd.index('-I')+1]=str(bad)
 elif label in ('overlapping-padding','unsupported-insertion'):cmd[cmd.index('-I')+1]=str(f/(label+'.bam'))
 elif label=='bad-format':cmd[-1]='TBI'
 elif label=='conflicting-options':cmd+=['--create-output-variant-index','false']
 else:
  i=cmd.index('--rust-experimental');del cmd[i:i+2]
 q=run(label,cmd);assert q.returncode!=0
 if protected:assert protected.read_bytes()==b'preserve'
 if not label.startswith('existing-'):assert not dest.exists()
 r['negative'][label]=q.stderr.strip();save()
for stage in ('Combine','Genotype'):
 base=r['commands']['A-R-'+stage]
 for mode in ('existing','crc','index'):
  cmd=base.copy();dest=out/(stage+'-'+mode);cmd[cmd.index('-O')+1]=str(dest)
  if mode=='existing':dest.mkdir();(dest/'keep').write_text('preserve')
  else:
   src=Path(cmd[cmd.index('-V')+1]);bad=out/(stage+'-'+mode+'.g.vcf.gz');b=bytearray(src.read_bytes())
   if mode=='crc':b[-36]^=1
   bad.write_bytes(b);idx=Path(str(bad)+'.csi');shutil.copyfile(str(src)+'.csi',idx)
   if mode=='index':idx.write_bytes(b'bad CSI')
   cmd[cmd.index('-V')+1]=str(bad)
  q=run(stage+'-'+mode,cmd);assert q.returncode!=0
  if mode=='existing':assert list(dest.iterdir())==[dest/'keep'] and (dest/'keep').read_text()=='preserve'
  else:assert not dest.exists()
  r['negative'][stage+'-'+mode]=q.stderr.strip();save()
cmd=r['commands']['A-native'].copy();cmd[cmd.index('-O')+1]=str(out/'race');ps=[subprocess.Popen(cmd,stdout=subprocess.PIPE,stderr=subprocess.PIPE,text=True,env=os.environ|{'PATH':''}) for _ in range(2)];[p.communicate() for p in ps];assert sorted(p.returncode==0 for p in ps)==[False,True];r['race_codes']=[p.returncode for p in ps]
assert set(p.name for p in (out/'race').iterdir())=={'sample.g.vcf.gz','sample.g.vcf.gz.csi'}
assert not [p for p in out.iterdir() if p.name.startswith('.')];r['complete']=True;save()
