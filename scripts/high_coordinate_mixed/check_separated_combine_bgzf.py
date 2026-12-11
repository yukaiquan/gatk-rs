"""External BGZF/CSI Caller input to restricted Combine; Broad uses TBI."""
import argparse,json,hashlib,subprocess,os,gzip,shutil,time
from pathlib import Path
import pysam
p=argparse.ArgumentParser(description=__doc__)
for n in ('fixture','case','binary','jar','output'):p.add_argument('--'+n,type=Path,required=True)
p.add_argument('--record-blocker',action='store_true');a=p.parse_args();case=a.case.resolve();f=a.fixture.resolve();o=a.output.resolve();o.mkdir(exist_ok=False);binary=a.binary.resolve();jar=a.jar.resolve();sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest();start=time.monotonic()
lock=json.loads((f/'results.json').read_text())
for n,h in lock['input_sha256'].items():assert sha(f/n)==h
assert sha(jar)=='882e180707e0e6887885853fc486fa54098620fe9a80bdcdaaa655c7e3861365'
prior=json.loads((case/'results.json').read_text());r={'commands':{},'runs':{},'comparisons':{},'queries':{},'inputs':{},'binary_sha256':sha(binary),'complete':False};rows=lambda p:[l for l in p.read_text().splitlines() if not l.startswith('#')]
def save():r['seconds']=time.monotonic()-start;(o/'results.json').write_text(json.dumps(r,indent=2)+'\n')
def run(n,cmd):
 q=subprocess.run(cmd,capture_output=True,text=True,env=os.environ|({'PATH':''} if cmd[0]==str(binary) else {}));r['commands'][n]=cmd;r['runs'][n]={'code':q.returncode,'error':q.stderr.strip() if q.returncode else None};(o/(n+'.log')).write_text(q.stdout+q.stderr);save();return q
for sample in ('A','R'):
 for impl in ('Rust','Broad'):
  src=case/(sample+'.'+impl+'.g.vcf');assert len(rows(src))==prior['comparisons'][sample+'-Caller']['rows'];assert rows(src)==rows(case/(sample+'.Broad.g.vcf'));r['inputs'][src.name]=sha(src)
  z=o/(sample+'.'+impl+'.g.vcf.gz');pysam.tabix_compress(str(src),str(z));pysam.tabix_index(str(z),preset='vcf',csi=impl=='Rust');assert gzip.decompress(z.read_bytes())==src.read_bytes()
  if impl=='Rust':
   tests=[]
   for lo,hi in [(400,400),(675,675),(676,1400),(1000,1000),(1475,1475),(1750,1750),(1751,1751),(400,1750)]:
    expected=[]
    for l in rows(src):
     c=l.split('\t');pos=int(c[1]);end=next((int(t[4:]) for t in c[7].split(';') if t.startswith('END=')),pos+len(c[3])-1)
     if pos<=hi and end>=lo:expected.append(l)
    with pysam.TabixFile(str(z),index=str(z)+'.csi') as t:actual=list(t.fetch('admissionSynthetic',lo-1,hi))
    assert actual==expected;tests.append([lo,hi,len(actual)])
   r['queries'][sample]=tests
for order in [('A','R'),('R','A')]:
 tag='-'.join(order)
 for impl in ('Broad','Rust'):
  dest=o/(tag+'.'+impl+'.g.vcf');cmd=([str(binary)] if impl=='Rust' else ['java','-Xmx512m','-jar',str(jar)])+['CombineGVCFs','-R',str(f/'ref.fa')]+sum([['-V',str(o/(s+'.'+impl+'.g.vcf.gz'))] for s in order],[])+['-O',str(dest),'--create-output-variant-index','false']
  if impl=='Rust':cmd+=['--rust-experimental','true','--rust-input-mode','rust-pair','--rust-index-format','CSI','--rust-check-csi-association','true']
  q=run(tag+'-'+impl,cmd)
  if q.returncode:assert a.record_blocker and impl=='Rust' and not dest.exists()
  else:assert rows(dest)==prior['comparisons'][tag+'-'+impl+'-Combine']['rows']
 if not a.record_blocker:assert rows(o/(tag+'.Rust.g.vcf'))==rows(o/(tag+'.Broad.g.vcf'));r['comparisons'][tag]={'rows':33,'equal':True}
if not a.record_blocker:
 r['negative']={}
 for sample in ('A','R'):
  src=o/(sample+'.Rust.g.vcf.gz');other=o/(('R' if sample=='A' else 'A')+'.Rust.g.vcf.gz')
  for label in ('missing-index','bad-index','wrong-index','different-contig','crc','eof','no-association'):
   n=sample+'-'+label;z=o/(n+'.g.vcf.gz');z.write_bytes(src.read_bytes());idx=Path(str(z)+'.csi')
   if label!='missing-index':shutil.copyfile(str(src)+'.csi',idx)
   if label=='bad-index':idx.write_bytes(b'invalid CSI')
   elif label=='wrong-index':shutil.copyfile(str(other)+'.csi',idx)
   elif label=='different-contig':
    text=o/(n+'.txt');text.write_text(gzip.decompress(src.read_bytes()).decode().replace('admissionSynthetic','wrongSynthetic'));z.unlink();idx.unlink();pysam.tabix_compress(str(text),str(z));pysam.tabix_index(str(z),preset='vcf',csi=True)
   elif label=='crc':b=bytearray(z.read_bytes());b[-36]^=1;z.write_bytes(b)
   elif label=='eof':z.write_bytes(z.read_bytes()[:-28])
   dest=o/(n+'.out.g.vcf');cmd=r['commands']['A-R-Rust'].copy();indices=[i for i,v in enumerate(cmd) if v=='-V'];cmd[indices[0 if sample=='A' else 1]+1]=str(z);cmd[cmd.index('-O')+1]=str(dest)
   if label=='no-association':i=cmd.index('--rust-check-csi-association');del cmd[i:i+2]
   q=run(n,cmd);assert q.returncode!=0 and not dest.exists(),n;r['negative'][n]=q.stderr.strip();save()
 dest=o/'A-R.Rust.g.vcf';before=sha(dest);q=run('existing',r['commands']['A-R-Rust']);assert q.returncode!=0 and sha(dest)==before
r['complete']=True;save()
