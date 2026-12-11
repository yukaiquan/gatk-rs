"""Fresh Broad overlapping-mate agreement/conflict differential; Rust stays closed."""
import argparse,hashlib,json,os,subprocess,time,collections
from pathlib import Path
import pysam
p=argparse.ArgumentParser(description=__doc__)
for n in ('fixture','paired-case','binary','jar','output'):p.add_argument('--'+n,type=Path,required=True)
a=p.parse_args();f=a.fixture.resolve();pc=a.paired_case.resolve();binary=a.binary.resolve();jar=a.jar.resolve();out=a.output.resolve();sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest();lock=json.loads((pc/'results.json').read_text());assert sha(pc/'paired.bam')==lock['inputs']['paired.bam'];assert sha(f/'ref.fa')==lock['inputs']['ref.fa'];assert sha(jar)==lock['jar_sha256'];out.mkdir(exist_ok=False);start=time.monotonic();r={'complete':False,'commands':{},'runs':{},'cases':{},'binary_sha256':sha(binary),'jar_sha256':sha(jar)}
def save():r['seconds']=time.monotonic()-start;(out/'results.json').write_text(json.dumps(r,indent=2)+'\n')
def run(n,cmd):
 q=subprocess.run(cmd,text=True,capture_output=True,env=os.environ|({'PATH':''} if cmd[0]==str(binary) else {}));r['commands'][n]=cmd;r['runs'][n]={'code':q.returncode,'error':q.stderr if q.returncode else None};(out/(n+'.log')).write_text(q.stdout+q.stderr);save();return q
with pysam.AlignmentFile(str(pc/'paired.bam')) as b:header=b.header;original=list(b)
with pysam.FastaFile(str(f/'ref.fa')) as fasta:seq=fasta.fetch('artificialHigh')
# Discover the sole artificial mismatch from actual first ends, not oracle rows.
sites={(x.reference_start+i,b) for x in original if x.is_read1 for i,b in enumerate(x.query_sequence) if b!=seq[x.reference_start+i]};assert len(sites)==1;site,alt=next(iter(sites));refbase=seq[site]
for case in ('agree','conflict'):
 records=[];changed=collections.Counter();pairs={}
 for x in original:pairs.setdefault(x.query_name,[]).append(x)
 for name,pair in sorted(pairs.items()):
  left=next(x for x in pair if x.is_read1);right=next(x for x in pair if x.is_read2);l=pysam.AlignedSegment.fromstring(left.to_string(),header);z=pysam.AlignedSegment.fromstring(right.to_string(),header);z.reference_start=l.reference_start+30;z.next_reference_start=l.reference_start;l.next_reference_start=z.reference_start;l.template_length=140;z.template_length=-140;bs=list(seq[z.reference_start:z.reference_start+110]);base=l.query_sequence[site-l.reference_start];bs[site-z.reference_start]=base
  if case=='conflict' and changed[base]<3:bs[site-z.reference_start]=alt if base==refbase else refbase;changed[base]+=1
  z.query_sequence=''.join(bs);z.query_qualities=[40]*110;records.extend([l,z])
 records.sort(key=lambda x:(x.reference_start,x.query_name,x.flag));bam=out/(case+'.bam')
 with pysam.AlignmentFile(str(bam),'wb',header=header) as dst:
  for x in records:dst.write(x)
 pysam.index(str(bam));counts=collections.Counter(x.query_sequence[site-x.reference_start] for x in records);assert counts=={refbase:30,alt:30}
 r['cases'][case]={'bam_sha256':sha(bam),'index_sha256':sha(Path(str(bam)+'.bai')),'fragments':30,'records_covering_site':60,'site':site+1,'input_base_counts':dict(counts),'discordant_fragments':sum(changed.values()),'input_qualities':sorted({q for x in records for q in x.query_qualities})};save()
 common=['HaplotypeCaller','-R',str(f/'ref.fa'),'-I',str(bam),'-L','artificialHigh:900-1400','-ERC','GVCF','--create-output-variant-index','false'];broad=out/(case+'.Broad.g.vcf');bamout=out/(case+'.aligned.bam');q=run(case+'-Broad',['java','-Xmx512m','-jar',str(jar)]+common+['-O',str(broad),'--bam-output',str(bamout)]);assert q.returncode==0
 data=[l for l in broad.read_text().splitlines() if not l.startswith('#')];vr=[l for l in data if l.split('\t')[4]!='<NON_REF>'];assert len(vr)==1;r['cases'][case]['Broad_rows']=data;r['cases'][case]['variant_rows']=vr
 if vr:
  c=vr[0].split('\t');r['cases'][case]['FORMAT']=dict(zip(c[8].split(':'),c[9].split(':')));r['cases'][case]['QUAL']=c[5];r['cases'][case]['INFO']=c[7]
 with pysam.VariantFile(str(broad)) as v:assert len(list(v))==len(data)
 quality=collections.Counter();names=set(pairs)
 with pysam.AlignmentFile(str(bamout)) as b:
  for x in b:
   if x.query_name not in names:continue
   for qpos,rpos in x.get_aligned_pairs(matches_only=True):
    if rpos==site:quality[(x.query_sequence[qpos],x.query_qualities[qpos])]+=1
 r['cases'][case]['bamout_site_base_quality_counts']=[{'base':b,'quality':q,'count':n} for (b,q),n in sorted(quality.items())]
 dest=out/(case+'.Rust.g.vcf');q=run(case+'-Rust',[str(binary)]+common+['--rust-experimental','true','-O',str(dest)]);assert q.returncode==2 and not dest.exists() and 'overlapping mates unsupported' in q.stderr;save()
agree=r['cases']['agree'];conflict=r['cases']['conflict']
assert agree['FORMAT']['DP']==conflict['FORMAT']['DP']=='60'
assert agree['FORMAT']['AD']==conflict['FORMAT']['AD']=='30,30,0'
assert agree['FORMAT']['PL']!=conflict['FORMAT']['PL'] and agree['QUAL']!=conflict['QUAL']
assert sum(x['count'] for x in agree['bamout_site_base_quality_counts'] if x['quality']==20)==60
assert sum(x['count'] for x in conflict['bamout_site_base_quality_counts'] if x['quality']==0)==12
r['first_data_difference']=next(({'row':i+1,'agree':a,'conflict':b} for i,(a,b) in enumerate(zip(agree['Broad_rows'],conflict['Broad_rows'])) if a!=b),None)
r['complete']=True;save()
