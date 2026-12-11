"""One-layer BGZF/CSI input differential; final output stays plain."""
import argparse,hashlib,json,os,subprocess,time,shutil,gzip
from pathlib import Path
import pysam
p=argparse.ArgumentParser(description=__doc__)
for k in ('fixture','case','binary','jar','output'):p.add_argument('--'+k,type=Path,required=True)
p.add_argument('--record-blocker',action='store_true');a=p.parse_args();case=a.case.resolve();fixture=a.fixture.resolve();out=a.output.resolve();out.mkdir(exist_ok=False);binary=a.binary.resolve();jar=a.jar.resolve();sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest();started=time.monotonic()
assert sha(jar)=='882e180707e0e6887885853fc486fa54098620fe9a80bdcdaaa655c7e3861365'
lock=json.loads((fixture/'results.json').read_text());ref=fixture/'ref.fa'
for n,h in lock['input_sha256'].items():assert sha(fixture/n)==h
prior=json.loads((case/'results.json').read_text());report={'commands':{},'runs':{},'comparisons':{},'queries':{},'binary_sha256':sha(binary),'inputs':{},'complete':False}
rows=lambda p:[l for l in p.read_text().splitlines() if not l.startswith('#')]
def save():
 report['seconds']=time.monotonic()-started;(out/'results.json').write_text(json.dumps(report,indent=2)+'\n')
def run(label,cmd):
 q=subprocess.run(cmd,capture_output=True,text=True,env=os.environ|({'PATH':''} if cmd[0]==str(binary) else {}));report['commands'][label]=cmd;report['runs'][label]={'code':q.returncode,'error':q.stderr.strip() if q.returncode else None};(out/(label+'.log')).write_text(q.stdout+q.stderr);save();return q
for tag in ('A-R','R-A'):
 for impl in ('Broad','Rust'):
  source=case/(tag+'.'+impl+'.g.vcf');assert rows(source)==prior['comparisons'][tag+'-'+impl+'-Combine']['rows'];report['inputs'][source.name]=sha(source)
  z=out/(tag+'.'+impl+'.g.vcf.gz');pysam.tabix_compress(str(source),str(z));pysam.tabix_index(str(z),preset='vcf',csi=impl=='Rust');assert gzip.decompress(z.read_bytes())==source.read_bytes()
  if impl=='Rust':
   # Independent HTSlib overlap queries, including block interiors and END.
   data=rows(source);query=[]
   for lo,hi in [(400,400),(675,675),(676,1400),(1000,1000),(400,1750),(1475,1475),(1750,1750),(1751,1751)]:
    expected=[]
    for l in data:
     c=l.split('\t');pos=int(c[1]);end=next((int(x[4:]) for x in c[7].split(';') if x.startswith('END=')),pos+len(c[3])-1)
     if pos<=hi and end>=lo:expected.append(l)
    with pysam.TabixFile(str(z),index=str(z)+'.csi') as t:actual=list(t.fetch('admissionSynthetic',lo-1,hi))
    assert actual==expected;query.append({'interval':[lo,hi],'records':len(actual)})
   report['queries'][tag]=query
  target=out/(tag+'.'+impl+'.vcf');prefix=[str(binary)] if impl=='Rust' else ['java','-Xmx512m','-jar',str(jar)]
  cmd=prefix+['GenotypeGVCFs','-R',str(ref),'-V',str(z),'-O',str(target),'--create-output-variant-index','false']
  if impl=='Rust':cmd+=['--rust-experimental','true','--rust-input-mode','rust-pair','--rust-index-format','CSI','--rust-check-csi-association','true']
  q=run(tag+'-'+impl,cmd)
  if q.returncode:assert impl=='Rust' and a.record_blocker and not target.exists()
  else:assert rows(target)==prior['comparisons'][tag+'-'+impl+'-Genotype']['rows']
 if not a.record_blocker:
  assert rows(out/(tag+'.Rust.vcf'))==rows(out/(tag+'.Broad.vcf'));report['comparisons'][tag]={'rows':2,'equal':True}
 save()
if not a.record_blocker:
 report['negative']={};src=out/'A-R.Rust.g.vcf.gz';original=src.read_bytes()
 for label in ('missing-index','wrong-index','late-crc','missing-eof','no-association','unsupported-source'):
  z=out/(label+'.g.vcf.gz');z.write_bytes(original);idx=Path(str(z)+'.csi')
  if label!='missing-index':shutil.copyfile(str(src)+'.csi',idx)
  if label=='wrong-index':
   text=out/'other.g.vcf';text.write_text((case/'A-R.Rust.g.vcf').read_text().replace('admissionSynthetic','otherSynthetic'));other=out/'other.g.vcf.gz';pysam.tabix_compress(str(text),str(other));pysam.tabix_index(str(other),preset='vcf',csi=True);shutil.copyfile(str(other)+'.csi',idx)
  elif label=='late-crc':
   b=bytearray(original);b[-36]^=1;z.write_bytes(b)
  elif label=='missing-eof':z.write_bytes(original[:-28])
  elif label=='unsupported-source':
   text=out/'unsupported-source.g.vcf';text.write_text((case/'A-R.Rust.g.vcf').read_text().replace('gatk-rust-native-combine-separated-dev','gatk-rust-native-combine-shared-dev'));z.unlink();idx.unlink();pysam.tabix_compress(str(text),str(z));pysam.tabix_index(str(z),preset='vcf',csi=True)
  dest=out/(label+'.vcf');cmd=report['commands']['A-R-Rust'].copy();cmd[cmd.index('-V')+1]=str(z);cmd[cmd.index('-O')+1]=str(dest)
  if label=='no-association':i=cmd.index('--rust-check-csi-association');del cmd[i:i+2]
  q=run(label,cmd);assert q.returncode!=0 and not dest.exists();report['negative'][label]=q.stderr.strip();save()
 target=out/'A-R.Rust.vcf';before=sha(target);q=run('existing',report['commands']['A-R-Rust']);assert q.returncode!=0 and sha(target)==before
report['complete']=True;save()
