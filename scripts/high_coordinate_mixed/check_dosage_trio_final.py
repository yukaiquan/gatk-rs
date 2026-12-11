"""Persisted native Rust merge -> independently computed final, Broad comparison only."""
import argparse,concurrent.futures,gzip,hashlib,json,os,subprocess
from pathlib import Path
import pysam
p=argparse.ArgumentParser()
for n in ('merge-evidence','jar','output'):p.add_argument('--'+n,type=Path,required=True)
p.add_argument('--wrong-reference',type=Path)
a=p.parse_args();m=a.merge_evidence.resolve();out=a.output.resolve();out.mkdir(exist_ok=False)
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
assert sha(a.jar)=='882e180707e0e6887885853fc486fa54098620fe9a80bdcdaaa655c7e3861365'
prior=json.loads((m/'results.json').read_text());oldcommands=json.loads((m/'commands.json').read_text());commands=[]
def run(cmd,label,rust=False):
 commands.append(cmd);r=subprocess.run(cmd,capture_output=True,text=True,env=os.environ|({'PATH':''} if rust else {}));(out/(label+'.log')).write_text(r.stdout+r.stderr);return r
def command(order,target):
 label='-'.join(order);c=next(c.copy() for c in oldcommands if c[0].endswith('check_absolute_dosage_trio_merge_dev') and c[-1]==str(m/(label+'-native')))
 c[0]=str(Path(c[0]).with_name('check_absolute_dosage_trio_genotype_dev'));c.insert(8,str(m/(label+'-native/sample.g.vcf.gz')));c[-1]=str(target);return c
rows=lambda s:[x for x in s.splitlines() if not x.startswith('#')]
def fields(s):
 f=s.split('\t');f[7]=dict(x.split('=',1) for x in f[7].split(';'));return f
def positive(rec):
 order=rec['order'];label='-'.join(order)
 for name,h in rec['hashes'].items():assert sha(m/(label+'-native')/name)==h
 target=out/(label+'-final');cmd=command(order,target);oracle=out/(label+'.broad.vcf')
 broad=['java','-Xmx512m','-jar',str(a.jar.resolve()),'GenotypeGVCFs','-R',cmd[4],'-V',str(m/(label+'.broad.g.vcf')),'-O',str(oracle),'-OVI','false'];r=run(broad,label+'-broad');assert r.returncode==0,r.stderr
 r=run(cmd,label+'-rust',True);assert r.returncode==0,r.stderr;assert 'full reference audits: 1' in r.stderr
 v=target/'final.vcf.gz';raw=v.read_bytes();assert raw.endswith(bytes.fromhex('1f8b08040000000000ff0600424302001b0003000000000000000000'));text=gzip.decompress(raw);actual=rows(text.decode());expected=rows(oracle.read_text());diff=[{'rust':x,'broad':y} for x,y in zip(actual,expected) if fields(x)!=fields(y)];(out/(label+'.diff.json')).write_text(json.dumps(diff,indent=2)+'\n');assert len(actual)==len(expected)==2 and not diff,(label,diff)
 with pysam.VariantFile(str(v)) as h:records=list(h);assert list(h.header.samples)==['DOSE2','REF','TWO']
 ranges=[(536871311,536871311),(536871312,536872312),(536872313,536872313),(536871700,536871900)]
 for r in records:ranges.extend([(r.pos-1,r.pos-1),(r.pos,r.pos),(r.pos+1,r.pos+1)])
 with pysam.VariantFile(str(v)) as h:
  for lo,hi in ranges:assert [str(r) for r in h.fetch('artificialHigh',lo-1,hi)]==[str(r) for r in records if r.pos<=hi and r.stop>=lo]
 hashes={x.name:sha(x) for x in target.iterdir()};r=run(cmd,label+'-exists',True);assert r.returncode!=0 and hashes=={x.name:sha(x) for x in target.iterdir()}
 return {'order':order,'fields_equal':True,'queries':len(ranges),'rows':actual,'hashes':hashes}
with concurrent.futures.ThreadPoolExecutor(max_workers=3) as pool:results=list(pool.map(positive,prior['results']))
order=prior['results'][0]['order'];original=m/('-'.join(order)+'-native/sample.g.vcf.gz');cases=[]
for label in ['CRC','truncated','wrong-csi']:
 folder=out/label;folder.mkdir();v=folder/'sample.g.vcf.gz';raw=original.read_bytes();v.write_bytes(raw);idx=Path(str(v)+'.csi');idx.write_bytes(Path(str(original)+'.csi').read_bytes())
 if label=='CRC':
  raw=bytearray(raw);size=int.from_bytes(raw[16:18],'little')+1;raw[size-8]^=1;v.write_bytes(raw)
 if label=='truncated':v.write_bytes(raw[:-28])
 if label=='wrong-csi':idx.write_bytes(Path(command(order,out/'unused')[-2]+'.csi').read_bytes())
 c=command(order,out/(label+'.absent'));c[8]=str(v);cases.append((label,c))
c=command(order,out/'wrong-receipt.absent');c[8]=c[-2];cases.append(('wrong-receipt',c))
c=command(order,out/'wrong-window.absent');c[6]='536871313';cases.append(('wrong-window',c))
c=command(order,out/'duplicate.absent');c[12:15]=c[9:12];cases.append(('duplicate',c))
c=command(order,out/'index-failure.absent');c[2]='/bin/false';cases.append(('index-failure',c))
if a.wrong_reference:
 c=command(order,out/'wrong-reference.absent');c[4]=str(a.wrong_reference.resolve());cases.append(('wrong-reference',c))
def negative(spec):
 label,c=spec;r=run(c,label,True);assert r.returncode!=0 and not Path(c[-1]).exists();return label,r.stderr.strip()
with concurrent.futures.ThreadPoolExecutor(max_workers=3) as pool:neg=dict(pool.map(negative,cases))
assert not list(out.glob('.gatk-dev-csi-*'))
report={'results':results,'negatives':neg,'reference_audits_per_success':1,'public_CLI_changed':False,'numerical_formula_changed':False,'HTSlib':'read-only queries','input':'persisted Rust BGZF/CSI; independent BAM replay before inference'}
(out/'results.json').write_text(json.dumps(report,indent=2)+'\n');(out/'commands.json').write_text(json.dumps(commands,indent=2)+'\n');print(json.dumps(report))
