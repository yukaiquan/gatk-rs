"""Installed, bounded two-active-region Caller differential and rejection controls."""
import argparse,hashlib,json,os,random,subprocess,time
from pathlib import Path
import pysam
p=argparse.ArgumentParser(description=__doc__)
for k in ('fixture','binary','jar','probe','output'):p.add_argument('--'+k,type=Path,required=True)
p.add_argument('--record-blocker',action='store_true')
a=p.parse_args();f=a.fixture.resolve();binary=a.binary.resolve();jar=a.jar.resolve();out=a.output.resolve();out.mkdir(exist_ok=False);start=time.monotonic()
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
locks=json.loads(Path(__file__).with_name('caller-cold-sha256.json').read_text())
for n,h in locks['inputs'].items():assert sha(f/n)==h
assert sha(jar)=='882e180707e0e6887885853fc486fa54098620fe9a80bdcdaaa655c7e3861365'
seed=2026121203;rng=random.Random(seed);bases=''.join(rng.choice('ACGT') for _ in range(2000));contig='admissionSynthetic'
kmers=[bases[i:i+15] for i in range(len(bases)-14)];assert len(kmers)==len(set(kmers))
ref=out/'ref.fa';ref.write_text('>'+contig+'\n'+'\n'.join(bases[i:i+80] for i in range(0,len(bases),80))+'\n');pysam.faidx(str(ref))
(out/'ref.dict').write_text('@HD\tVN:1.6\tSO:unsorted\n@SQ\tSN:'+contig+'\tLN:2000\tM5:'+hashlib.md5(bases.encode()).hexdigest()+'\n')
with pysam.AlignmentFile(str(f/'A.bam')) as source:template=list(source);header=source.header.to_dict()
header['SQ']=[{'SN':contig,'LN':2000}];header['HD']={'VN':'1.6','SO':'coordinate'}
# Reuse verified single-M read lengths, qualities, strand flags and offset distribution.
old_site=1168;sites=[674,1474];geometry=[]
with pysam.FastaFile(str(f/'ref.fa')) as original_ref:old_base=original_ref.fetch(template[0].reference_name,old_site,old_site+1)
selected=[];counts=[0,0]
for read in template:
 group=int(read.query_sequence[old_site-read.reference_start]!=old_base)
 if counts[group]<12:selected.append(read);counts[group]+=1
assert counts==[12,12];template=selected
with pysam.AlignmentFile(str(out/'reads.bam'),'wb',header=header) as dst:
 for n,pos in enumerate(sites):
  for i,old in enumerate(template):
   assert old.cigartuples==[(0,old.query_length)] and old.flag in (0,16)
   offset=old.reference_start-old_site;left=pos+offset;seq=list(bases[left:left+old.query_length]);allele=old.query_sequence[old_site-old.reference_start]!=old_base
   if allele:seq[pos-left]=next(c for c in 'ACGT' if c!=bases[pos])
   read=pysam.AlignedSegment();read.query_name=f'cluster{n}_read{i}';read.query_sequence=''.join(seq);read.flag=old.flag;read.reference_id=0;read.reference_start=left;read.mapping_quality=old.mapping_quality;read.cigartuples=[(0,len(seq))];read.query_qualities=[40]*len(seq)
   if old.has_tag('RG'):read.set_tag('RG',old.get_tag('RG'))
   dst.write(read);geometry.append((left,left+len(seq),n))
pysam.index(str(out/'reads.bam'));assert max(e for s,e,n in geometry if n==0)<min(s for s,e,n in geometry if n==1)
report={'seed':seed,'input_sha256':{n:sha(out/n) for n in ('ref.fa','ref.fa.fai','ref.dict','reads.bam','reads.bam.bai')},'binary_sha256':sha(binary),'jar_sha256':sha(jar),'events':[s+1 for s in sites],'read_clusters':[[min(s for s,e,n in geometry if n==i)+1,max(e for s,e,n in geometry if n==i)] for i in (0,1)],'shared_reads':0,'commands':{},'runs':{},'complete':False}
def save():
 report['seconds']=time.monotonic()-start;(out/'results.json').write_text(json.dumps(report,indent=2)+'\n')

for impl,prefix,extra in [('Broad',['java','-Xmx512m','-jar',str(jar)],[]),('Rust',[str(binary)],['--rust-experimental','true'])]:
 dest=out/(impl+'.g.vcf');cmd=prefix+['HaplotypeCaller','-R',str(ref),'-I',str(out/'reads.bam'),'-L',contig+':400-1750','-ERC','GVCF','--create-output-variant-index','false','-O',str(dest)]+extra
 q=subprocess.run(cmd,capture_output=True,text=True,env=os.environ|({'PATH':''} if impl=='Rust' else {}));(out/(impl+'.log')).write_text(q.stdout+q.stderr);report['commands'][impl]=cmd;report['runs'][impl]={'code':q.returncode,'error':q.stderr.strip() if q.returncode else None,'output_exists':dest.exists()};save()
 if q.returncode:assert not dest.exists()
 else:report['runs'][impl]['rows']=[l for l in dest.read_text().splitlines() if not l.startswith('#')]
 assert impl!='Broad' or q.returncode==0
cmd=[str(a.probe.resolve()),'separated',str(out/'reads.bam'),str(ref),contig+':400-1750'];q=subprocess.run(cmd,capture_output=True,text=True,env=os.environ|{'PATH':''});(out/'dev.log').write_text(q.stderr);report['commands']['development']=cmd;report['runs']['development']={'code':q.returncode,'error':q.stderr.strip()};save();assert q.returncode==0
actual=[l for l in q.stdout.splitlines() if not l.startswith('#')];expected=report['runs']['Broad']['rows'];report['development_comparison']={'counts':[len(actual),len(expected)],'equal':actual==expected,'first_difference':next(({'row':i+1,'Rust':x,'Broad':y} for i,(x,y) in enumerate(zip(actual,expected)) if x!=y),None)}
(out/'development.g.vcf').write_text(q.stdout);report['complete']=False
if not a.record_blocker:
 assert report['runs']['Rust']['code']==0 and report['runs']['Rust']['rows']==expected
save();print(json.dumps(report['development_comparison'],indent=2));assert actual==expected
# Installed rejection controls are made from raw artificial reads, never oracle records.
if not a.record_blocker:
 report['negative']={}
 for label in ('overlapping-padding','unsupported-insertion'):
  bam=out/(label+'.bam')
  with pysam.AlignmentFile(str(out/'reads.bam')) as src,pysam.AlignmentFile(str(bam),'wb',header=src.header) as dst:
   for read in src:
    seq=read.query_sequence;quality=list(read.query_qualities)
    if label=='overlapping-padding' and read.query_name.startswith('cluster1_'):
     alt=seq[1474-read.reference_start]!=bases[1474];read.reference_start-=540
     seq=list(bases[read.reference_start:read.reference_start+len(seq)])
     if alt:seq[934-read.reference_start]=next(c for c in 'ACGT' if c!=bases[934])
     seq=''.join(seq)
    if label=='unsupported-insertion':
     seq=seq[:55]+'A'+seq[55:];quality.insert(55,40);read.cigartuples=[(0,55),(1,1),(0,len(seq)-56)]
    read.query_sequence=seq;read.query_qualities=quality;dst.write(read)
  pysam.index(str(bam));dest=out/(label+'.g.vcf');cmd=report['commands']['Rust'].copy();cmd[cmd.index('-I')+1]=str(bam);cmd[cmd.index('-O')+1]=str(dest)
  q=subprocess.run(cmd,capture_output=True,text=True,env=os.environ|{'PATH':''});report['negative'][label]={'code':q.returncode,'error':q.stderr.strip(),'output_exists':dest.exists(),'command':cmd};save();assert q.returncode!=0 and not dest.exists(),label
 dest=out/'Rust.g.vcf';before=sha(dest);q=subprocess.run(report['commands']['Rust'],capture_output=True,text=True,env=os.environ|{'PATH':''});assert q.returncode!=0 and sha(dest)==before;report['no_clobber']=True
 cmd=report['commands']['Rust'][:-2];cmd[cmd.index('-O')+1]=str(out/'default.g.vcf');q=subprocess.run(cmd,capture_output=True,text=True,env=os.environ|{'PATH':''});assert q.returncode!=0 and not (out/'default.g.vcf').exists();report['default_rejected']=True
 with pysam.VariantFile(str(dest)) as v:assert len(list(v))==len(expected)
 report['complete']=True;save()
