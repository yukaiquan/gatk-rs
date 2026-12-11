"""Independent Broad merge oracle and native Rust two-contributor merge acceptance."""
import argparse, concurrent.futures, gzip, hashlib, json, os, subprocess
from pathlib import Path
import pysam
p=argparse.ArgumentParser()
for n in ('fixture','dosage','bundles','dosage-bundle','jar','bin-dir','indexer','output'):p.add_argument('--'+n,type=Path,required=True)
a=p.parse_args();f=a.fixture.resolve();d=a.dosage.resolve();out=a.output.resolve();out.mkdir(exist_ok=False)
def sha(p):
 with p.open('rb') as h:return hashlib.file_digest(h,'sha256').hexdigest()
for name,h in json.loads((f/'input-sha256.json').read_text()).items():assert sha(f/name)==h
for name,h in json.loads((f/'sha256.json').read_text()).items():assert sha(f/name)==h
for name,h in json.loads((d/'manifest.json').read_text())['files'].items():assert sha(d/name)==h
assert sha(a.jar)=='882e180707e0e6887885853fc486fa54098620fe9a80bdcdaaa655c7e3861365'
parts={'TWO':['snps',str(f/'TWO.bam'),str(a.bundles.resolve()/'TWO/sample.g.vcf.gz')],'REF':['covered',str(f/'REF.bam'),str(a.bundles.resolve()/'REF/sample.g.vcf.gz')],'DOSE2':['dosage',str(d/'DOSE2.bam'),str(a.dosage_bundle.resolve()/'sample.g.vcf.gz')]}
orders=[('TWO','REF','DOSE2'),('DOSE2','TWO','REF'),('REF','DOSE2','TWO')];commands=[]
def run(cmd,label,rust=False):
 commands.append(cmd);r=subprocess.run(cmd,capture_output=True,text=True,env=os.environ|({'PATH':''} if rust else {}));(out/(label+'.log')).write_text(r.stdout+r.stderr);return r
# Independent original BAM Caller reruns, never Rust inputs.
for name in parts:
 cmd=['java','-Xmx512m','-jar',str(a.jar.resolve()),'HaplotypeCaller','-R',str(f/'ref.fa'),'-I',parts[name][1],'-L','artificialHigh:536871312-536872312','-ERC','GVCF','--sample-ploidy','6','-O',str(out/(name+'.g.vcf')),'-OVI','false']
 r=run(cmd,'broad-'+name);assert r.returncode==0,r.stderr
 old=d/'broad.g.vcf' if name=='DOSE2' else f/(name+'-full.g.vcf')
 rows=lambda s:[x for x in s.splitlines() if not x.startswith('#')]
 assert rows((out/(name+'.g.vcf')).read_text())==rows(old.read_text())
def rustcmd(order,target,bundle=True):
 return [str(a.bin_dir.resolve()/'check_absolute_dosage_trio_merge_dev')]+(['--output-csi-bundle',str(a.indexer.resolve())] if bundle else [])+['--csi',str(f/'ref.fa'),'artificialHigh','536871312','536872312']+sum([parts[s] for s in order],[])+[str(target)]
def positive(order):
 label='-'.join(order);oracle=out/(label+'.broad.g.vcf');cmd=['java','-Xmx512m','-jar',str(a.jar.resolve()),'CombineGVCFs','-R',str(f/'ref.fa')]+sum([['-V',str(out/(s+'.g.vcf'))] for s in order],[])+['-O',str(oracle),'-OVI','false'];r=run(cmd,label+'-broad');assert r.returncode==0,r.stderr
 target=out/(label+'-native');r=run(rustcmd(order,target),label+'-rust',True);assert r.returncode==0,r.stderr;assert 'full reference audits: 1' in r.stderr
 v=target/'sample.g.vcf.gz';assert v.read_bytes().endswith(bytes.fromhex('1f8b08040000000000ff0600424302001b0003000000000000000000'));text=gzip.decompress(v.read_bytes());actual=rows(text.decode());expected=rows(oracle.read_text())
 (out/(label+'.diff.json')).write_text(json.dumps([(x,y) for x,y in zip(actual,expected) if x!=y],indent=2)+'\n');assert actual==expected,(label,'data rows differ')
 plain=out/(label+'.rust.g.vcf');r=run(rustcmd(order,plain,False),label+'-plain',True);assert r.returncode==0 and plain.read_bytes()==text,r.stderr
 with pysam.VariantFile(str(v)) as h:records=list(h);assert list(h.header.samples)==['DOSE2','REF','TWO']
 queries={(536871311,536871311),(536872313,536872313),(536871312,536872312),(536871700,536871900)}
 for x in records:
  for pos in (x.pos-1,x.pos,x.stop,x.stop+1):queries.add((pos,pos))
  queries.add((x.stop-1,x.stop+1))
 with pysam.VariantFile(str(v)) as h:
  for lo,hi in queries:assert [str(x) for x in h.fetch('artificialHigh',lo-1,hi)]==[str(x) for x in records if x.pos<=hi and x.stop>=lo]
 before={x.name:sha(x) for x in target.iterdir()};r=run(rustcmd(order,target),label+'-exists',True);assert r.returncode!=0 and before=={x.name:sha(x) for x in target.iterdir()}
 return {'order':order,'rows':len(records),'queries':len(queries),'whole_plain_bytes_equal':True,'Broad_rows_byte_equal':True,'hashes':before}
with concurrent.futures.ThreadPoolExecutor(max_workers=3) as pool:results=list(pool.map(positive,orders))
cases=[];order=orders[0]
for label in ['wrong-csi','CRC','truncated']:
 folder=out/label;folder.mkdir();v=folder/'sample.g.vcf.gz';raw=Path(parts['DOSE2'][2]).read_bytes();v.write_bytes(raw);idx=Path(str(v)+'.csi');idx.write_bytes(Path(parts['DOSE2'][2]+'.csi').read_bytes())
 if label=='wrong-csi':idx.write_bytes(Path(parts['REF'][2]+'.csi').read_bytes())
 if label=='truncated':v.write_bytes(raw[:-28])
 if label=='CRC':
  raw=bytearray(raw);size=int.from_bytes(raw[16:18],'little')+1;raw[size-8]^=1;v.write_bytes(raw)
 cmd=rustcmd(order,out/(label+'.absent'));cmd[-2]=str(v);cases.append((label,cmd))
cmd=rustcmd(order,out/'wrong-replay.absent');cmd[-2]=parts['TWO'][2];cases.append(('wrong-replay',cmd))
cmd=rustcmd(order,out/'wrong-window.absent');cmd[6]='536871313';cases.append(('wrong-window',cmd))
cmd=rustcmd(order,out/'duplicate.absent');cmd[11:14]=cmd[8:11];cases.append(('duplicate',cmd))
cmd=rustcmd(order,out/'index-failure.absent');cmd[2]='/bin/false';cases.append(('index-failure',cmd))
def negative(case):
 label,cmd=case;r=run(cmd,label,True);assert r.returncode!=0 and not Path(cmd[-1]).exists();return label,r.stderr.strip()
with concurrent.futures.ThreadPoolExecutor(max_workers=3) as pool:neg=dict(pool.map(negative,cases))
assert not list(out.glob('.gatk-dev-csi-*'))
report={'results':results,'negatives':neg,'reference_audits_per_success':1,'public_CLI_changed':False,'final_genotyping_verified':False,'CSI':'complete sequential layout association; HTSlib read-only END queries, not content identity'}
(out/'results.json').write_text(json.dumps(report,indent=2)+'\n');(out/'commands.json').write_text(json.dumps(commands,indent=2)+'\n');print(json.dumps(report))
