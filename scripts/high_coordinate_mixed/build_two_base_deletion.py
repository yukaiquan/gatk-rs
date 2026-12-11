"""Independent artificial 2D Caller oracle and pre-change Rust guard capture."""
import argparse,hashlib,json,os,random,subprocess,time
from pathlib import Path
import pysam
p=argparse.ArgumentParser(description=__doc__)
for n in ('fixture','jar','binary','output'):p.add_argument('--'+n,type=Path,required=True)
a=p.parse_args();o=a.output.resolve();o.mkdir(exist_ok=False);f=a.fixture.resolve();ref=f/'ref.fa'
def sha(p):
 with p.open('rb') as h:return hashlib.file_digest(h,'sha256').hexdigest()
locked=json.loads((f/'results.json').read_text());assert sha(ref)==locked['input_hashes']['ref.fa'];assert sha(a.jar)=='882e180707e0e6887885853fc486fa54098620fe9a80bdcdaaa655c7e3861365'
contig=locked['contig'];anchor=locked['anchor'];region=locked['geometry']['region'];rng=random.Random(819273)
with pysam.FastaFile(str(ref)) as h:
 anchor=next(p for p in range(anchor,anchor+30) if len(set(h.fetch(contig,p-1,p+3)))==4)
 flanks=h.fetch(contig,anchor-1,anchor+3)
 deleted=flanks[1:3]
 offsets=sorted(rng.sample(range(20),15));header={'HD':{'VN':'1.6','SO':'coordinate'},'SQ':[{'SN':contig,'LN':h.get_reference_length(contig)}],'RG':[{'ID':'DELETE2','SM':'DELETE2','PL':'ILLUMINA'}]}
 with pysam.AlignmentFile(str(o/'DELETE2.bam'),'wb',header=header) as dst:
  for j,offset in enumerate(offsets):
   pos=anchor-70+offset;seq=h.fetch(contig,pos,pos+110);split=anchor-pos
   for strand in (0,1):
    alt=strand==0;r=pysam.AlignedSegment(dst.header);r.query_name=f'artificial_{rng.getrandbits(48)}';r.reference_id=0;r.reference_start=pos;r.flag=16 if strand else 0;r.mapping_quality=60;r.cigartuples=[(0,split),(2,2),(0,110-split-2)] if alt else [(0,110)];r.query_sequence=seq[:split]+seq[split+2:] if alt else seq;r.query_qualities=[40]*len(r.query_sequence);r.set_tag('RG','DELETE2');dst.write(r)
pysam.index('-c',str(o/'DELETE2.bam'));commands={};stages={}
def run(label,c,empty=False):
 commands[label]=c;t=time.monotonic();q=subprocess.run(c,capture_output=True,text=True,env=os.environ|({'PATH':''} if empty else {}));(o/(label+'.log')).write_text(q.stdout+q.stderr);stages[label]={'returncode':q.returncode,'seconds':time.monotonic()-t};return q
q=run('Broad',['java','-Xmx512m','-jar',str(a.jar.resolve()),'HaplotypeCaller','-R',str(ref),'-I',str(o/'DELETE2.bam'),'-L',region,'--sample-ploidy','6','-ERC','GVCF','-OVI','false','-O',str(o/'DELETE2.broad.g.vcf')]);assert q.returncode==0,q.stderr
rows=[s for s in (o/'DELETE2.broad.g.vcf').read_text().splitlines() if not s.startswith('#')];v=[r.split('\t') for r in rows if r.split('\t')[4]!='<NON_REF>'];assert len(v)==1 and int(v[0][1])==anchor and v[0][3]==flanks[:3] and v[0][4]==flanks[0]+',<NON_REF>'
q=run('Rust-before',[str(a.binary.resolve()),str(ref),str(o/'DELETE2.bam'),region,str(o/'before.g.vcf')],True)
report={'seed':819273,'contig':contig,'anchor':anchor,'deleted':deleted,'flanks':flanks,'offsets':offsets,'region':region,'Broad_rows':rows,'stages':stages,'before_error':q.stderr,'before_output_exists':(o/'before.g.vcf').exists(),'hashes':{x.name:sha(x) for x in o.iterdir() if x.suffix in ('.bam','.csi','.vcf')},'reference_sha256':sha(ref)}
(o/'commands.json').write_text(json.dumps(commands,indent=2)+'\n');(o/'results.json').write_text(json.dumps(report,indent=2)+'\n');print(json.dumps({k:v for k,v in report.items() if k not in ('Broad_rows','hashes')}))
