"""Independent artificial 2I Caller oracle and pre-change Rust guard capture."""
import argparse,hashlib,json,os,random,subprocess,time
from pathlib import Path
import pysam
p=argparse.ArgumentParser(description=__doc__)
for n in ('fixture','jar','binary','output'):p.add_argument('--'+n,type=Path,required=True)
a=p.parse_args();o=a.output.resolve();o.mkdir(exist_ok=False);f=a.fixture.resolve();ref=f/'ref.fa'
def sha(p):
 with p.open('rb') as h:return hashlib.file_digest(h,'sha256').hexdigest()
locked=json.loads((f/'results.json').read_text());assert sha(ref)==locked['input_hashes']['ref.fa'];assert sha(a.jar)=='882e180707e0e6887885853fc486fa54098620fe9a80bdcdaaa655c7e3861365'
contig=locked['contig'];anchor=locked['anchor'];region=locked['geometry']['region'];rng=random.Random(713902)
with pysam.FastaFile(str(ref)) as h:
 flanks=h.fetch(contig,anchor-1,anchor+1)
 inserted=next(x+y for x in 'ACGT' for y in 'ACGT' if x!=y and y!=flanks[0] and x!=flanks[1])
 offsets=sorted(rng.sample(range(20),15));header={'HD':{'VN':'1.6','SO':'coordinate'},'SQ':[{'SN':contig,'LN':h.get_reference_length(contig)}],'RG':[{'ID':'INSERT2','SM':'INSERT2','PL':'ILLUMINA'}]}
 with pysam.AlignmentFile(str(o/'INSERT2.bam'),'wb',header=header) as dst:
  for j,offset in enumerate(offsets):
   pos=anchor-70+offset;seq=h.fetch(contig,pos,pos+110);split=anchor-pos
   for strand in (0,1):
    alt=strand==0;r=pysam.AlignedSegment(dst.header);r.query_name=f'artificial_{rng.getrandbits(48)}';r.reference_id=0;r.reference_start=pos;r.flag=16 if strand else 0;r.mapping_quality=60;r.cigartuples=[(0,split),(1,2),(0,110-split)] if alt else [(0,110)];r.query_sequence=seq[:split]+inserted+seq[split:] if alt else seq;r.query_qualities=[40]*len(r.query_sequence);r.set_tag('RG','INSERT2');dst.write(r)
pysam.index('-c',str(o/'INSERT2.bam'));commands={};stages={}
def run(label,c,empty=False):
 commands[label]=c;t=time.monotonic();q=subprocess.run(c,capture_output=True,text=True,env=os.environ|({'PATH':''} if empty else {}));(o/(label+'.log')).write_text(q.stdout+q.stderr);stages[label]={'returncode':q.returncode,'seconds':time.monotonic()-t};return q
q=run('Broad',['java','-Xmx512m','-jar',str(a.jar.resolve()),'HaplotypeCaller','-R',str(ref),'-I',str(o/'INSERT2.bam'),'-L',region,'--sample-ploidy','6','-ERC','GVCF','-OVI','false','-O',str(o/'INSERT2.broad.g.vcf')]);assert q.returncode==0,q.stderr
rows=[s for s in (o/'INSERT2.broad.g.vcf').read_text().splitlines() if not s.startswith('#')];v=[r.split('\t') for r in rows if r.split('\t')[4]!='<NON_REF>'];assert len(v)==1 and int(v[0][1])==anchor and v[0][4]==v[0][3]+inserted+',<NON_REF>'
q=run('Rust-before',[str(a.binary.resolve()),str(ref),str(o/'INSERT2.bam'),region,str(o/'before.g.vcf')],True)
report={'seed':713902,'contig':contig,'anchor':anchor,'inserted':inserted,'flanks':flanks,'offsets':offsets,'region':region,'Broad_rows':rows,'stages':stages,'before_error':q.stderr,'before_output_exists':(o/'before.g.vcf').exists(),'hashes':{x.name:sha(x) for x in o.iterdir() if x.suffix in ('.bam','.csi','.vcf')},'reference_sha256':sha(ref)}
(o/'commands.json').write_text(json.dumps(commands,indent=2)+'\n');(o/'results.json').write_text(json.dumps(report,indent=2)+'\n');print(json.dumps({k:v for k,v in report.items() if k not in ('Broad_rows','hashes')}))
