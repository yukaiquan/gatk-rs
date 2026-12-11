"""Paired-aware development rows vs fresh Broad; no formal admission changes."""
import argparse,hashlib,json,os,random,subprocess,time
from pathlib import Path
import pysam
p=argparse.ArgumentParser(description=__doc__)
for n in ('fixture','first-case','probe','binary','jar','output'):p.add_argument('--'+n,type=Path,required=True)
a=p.parse_args();f=a.fixture.resolve();first=a.first_case.resolve();probe=a.probe.resolve();jar=a.jar.resolve();binary=a.binary.resolve();out=a.output.resolve();sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
lock=json.loads((first/'results.json').read_text())
assert sha(first/'paired.bam')==lock['inputs']['paired.bam'];assert sha(f/'ref.fa')==lock['inputs']['ref.fa'];assert sha(jar)==lock['jar_sha256'];out.mkdir(exist_ok=False)
r={'complete':False,'commands':{},'runs':{},'comparisons':{},'negative':{},'probe_sha256':sha(probe),'jar_sha256':sha(jar),'inputs':{}};start=time.monotonic()
def save():r['seconds']=time.monotonic()-start;(out/'results.json').write_text(json.dumps(r,indent=2)+'\n')
def run(n,cmd):
 q=subprocess.run(cmd,text=True,capture_output=True,env=os.environ|({'PATH':''} if cmd[0] in (str(probe),str(binary)) else {}));r['commands'][n]=cmd;r['runs'][n]={'code':q.returncode,'stderr':q.stderr if q.returncode else None};(out/(n+'.log')).write_text(q.stderr);(out/(n+'.rows')).write_text(q.stdout);save();return q
# Independent deterministic reference, site, names, allele, and first/second identity.
rng=random.Random(812771);seq=''.join(rng.choice('ACGT') for _ in range(1800));ref=out/'independent.fa';ref.write_text('>pairedIndependent\n'+seq+'\n');pysam.faidx(str(ref));(out/'independent.dict').write_text('@HD\tVN:1.6\n@SQ\tSN:pairedIndependent\tLN:1800\tM5:'+hashlib.md5(seq.encode()).hexdigest()+'\n')
h={'HD':{'VN':'1.6','SO':'coordinate'},'SQ':[{'SN':'pairedIndependent','LN':1800}],'RG':[{'ID':'ind','SM':'independentPair','PL':'ILLUMINA','LB':'synthetic','PU':'ind'}]};header=pysam.AlignmentHeader.from_dict(h);records=[];site=650;alt=next(b for b in 'TGCA' if b!=seq[site-1])
for i in range(24):
 left=580+i%8;right=left+180;length=100;span=280
 for pos,flag,mate,tlen in [(left,163,right,span),(right,83,left,-span)]:
  x=pysam.AlignedSegment(header);x.query_name=f'independent_{i}';x.flag=flag;x.reference_id=0;x.reference_start=pos;x.next_reference_id=0;x.next_reference_start=mate;x.template_length=tlen;x.mapping_quality=60;x.cigartuples=[(0,length)];bases=list(seq[pos:pos+length])
  if pos==left and i%2==0:bases[site-1-pos]=alt
  x.query_sequence=''.join(bases);x.query_qualities=[40]*length;x.set_tag('RG','ind');records.append(x)
records.sort(key=lambda x:(x.reference_start,x.query_name));bam=out/'independent.bam'
with pysam.AlignmentFile(str(bam),'wb',header=header) as dst:
 for x in records:dst.write(x)
pysam.index(str(bam))
for label,b,refpath,interval in [('original',first/'paired.bam',f/'ref.fa','artificialHigh:900-1400'),('independent',bam,ref,'pairedIndependent:500-950')]:
 r['inputs'][label]={'bam':sha(b),'reference':sha(refpath)};broad=out/(label+'.Broad.g.vcf');cmd=['java','-Xmx512m','-jar',str(jar),'HaplotypeCaller','-R',str(refpath),'-I',str(b),'-L',interval,'-ERC','GVCF','--create-output-variant-index','false','-O',str(broad)];assert run(label+'-Broad',cmd).returncode==0
 q=run(label+'-Rust',[str(probe),str(b),str(refpath),interval]);expected=[l for l in broad.read_text().splitlines() if not l.startswith('#')];actual=q.stdout.splitlines();d=next(((i,x,y) for i,(x,y) in enumerate(zip(actual,expected)) if x!=y),None);r['comparisons'][label]={'Rust_rows':len(actual),'Broad_rows':len(expected),'equal':actual==expected,'first_difference':d,'actual':actual,'expected':expected};save();assert q.returncode==0 and actual==expected
 dest=out/(label+'.formal.g.vcf');q=run(label+'-formal',[str(binary),'HaplotypeCaller','--rust-experimental','true','-R',str(refpath),'-I',str(b),'-L',interval,'-ERC','GVCF','--create-output-variant-index','false','-O',str(dest)]);assert q.returncode==2 and not dest.exists() and 'unpaired' in q.stderr
# Mutations preserve paired status. They are invalid/unsupported evidence, not unpaired fallbacks.
for label in ('mate-position','overlap','abnormal-flag','orphan'):
 changed=[pysam.AlignedSegment.fromstring(x.to_string(),header) for x in records]
 if label=='mate-position':changed[0].next_reference_start+=1
 elif label=='abnormal-flag':changed[0].flag|=1024
 elif label=='orphan':changed=changed[1:]
 else:
  for x in changed:
   if x.is_reverse:
    x.reference_start-=110;x.query_sequence=seq[x.reference_start:x.reference_start+100];x.query_qualities=[40]*100;x.template_length=-170
   else:x.next_reference_start-=110;x.template_length=170
  changed.sort(key=lambda x:(x.reference_start,x.query_name))
 bad=out/(label+'.bam')
 with pysam.AlignmentFile(str(bad),'wb',header=header) as dst:
  for x in changed:dst.write(x)
 pysam.index(str(bad));q=run(label,[str(probe),str(bad),str(ref),'pairedIndependent:500-950']);assert q.returncode!=0 and q.stdout=='';r['negative'][label]=q.stderr.strip();save()
r['complete']=True;save()
