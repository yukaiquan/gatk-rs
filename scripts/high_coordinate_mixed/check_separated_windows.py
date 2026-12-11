"""Artificial separated-read SNP differential: whole request versus two partitions."""
import argparse,hashlib,json,os,random,subprocess,time
from pathlib import Path
import pysam
p=argparse.ArgumentParser(description=__doc__)
for k in ('fixture','binary','jar','output'):p.add_argument('--'+k,type=Path,required=True)
a=p.parse_args();f=a.fixture.resolve();binary=a.binary.resolve();jar=a.jar.resolve();out=a.output.resolve();out.mkdir(exist_ok=False);start=time.monotonic()
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
locks=json.loads(Path(__file__).with_name('caller-cold-sha256.json').read_text())
for n,h in locks['inputs'].items():assert sha(f/n)==h
assert sha(jar)=='882e180707e0e6887885853fc486fa54098620fe9a80bdcdaaa655c7e3861365'
seed=2026121102;rng=random.Random(seed);bases=''.join(rng.choice('ACGT') for _ in range(2000));contig='separatedSynthetic'
kmers=[bases[i:i+15] for i in range(len(bases)-14)];assert len(kmers)==len(set(kmers))
ref=out/'ref.fa';ref.write_text('>'+contig+'\n'+'\n'.join(bases[i:i+80] for i in range(0,len(bases),80))+'\n');pysam.faidx(str(ref))
(out/'ref.dict').write_text('@HD\tVN:1.6\tSO:unsorted\n@SQ\tSN:'+contig+'\tLN:2000\tM5:'+hashlib.md5(bases.encode()).hexdigest()+'\n')
with pysam.AlignmentFile(str(f/'A.bam')) as source:template=list(source);header=source.header.to_dict()
header['SQ']=[{'SN':contig,'LN':2000}];header['HD']={'VN':'1.6','SO':'coordinate'}
# Reuse verified single-M read lengths, qualities, strand flags and offset distribution.
old_site=1168;sites=[599,1399];geometry=[]
with pysam.FastaFile(str(f/'ref.fa')) as original_ref:old_base=original_ref.fetch(template[0].reference_name,old_site,old_site+1)
with pysam.AlignmentFile(str(out/'reads.bam'),'wb',header=header) as dst:
 for n,pos in enumerate(sites):
  for i,old in enumerate(template):
   assert old.cigartuples==[(0,old.query_length)] and old.flag in (0,16)
   offset=old.reference_start-old_site;left=pos+offset;seq=list(bases[left:left+old.query_length]);allele=old.query_sequence[old_site-old.reference_start]!=old_base
   if allele:seq[pos-left]=next(c for c in 'ACGT' if c!=bases[pos])
   read=pysam.AlignedSegment();read.query_name=f'cluster{n}_read{i}';read.query_sequence=''.join(seq);read.flag=old.flag;read.reference_id=0;read.reference_start=left;read.mapping_quality=old.mapping_quality;read.cigartuples=[(0,len(seq))];read.query_qualities=old.query_qualities
   if old.has_tag('RG'):read.set_tag('RG',old.get_tag('RG'))
   dst.write(read);geometry.append((left,left+len(seq),n))
pysam.index(str(out/'reads.bam'));assert max(e for s,e,n in geometry if n==0)<min(s for s,e,n in geometry if n==1)
report={'seed':seed,'input_sha256':{n:sha(out/n) for n in ('ref.fa','ref.fa.fai','ref.dict','reads.bam','reads.bam.bai')},'binary_sha256':sha(binary),'jar_sha256':sha(jar),'events':[s+1 for s in sites],'read_clusters':[[min(s for s,e,n in geometry if n==i)+1,max(e for s,e,n in geometry if n==i)] for i in (0,1)],'shared_reads':0,'commands':{},'runs':{},'complete':False}
def save():
 report['seconds']=time.monotonic()-start;(out/'results.json').write_text(json.dumps(report,indent=2)+'\n')
for name,region in [('whole','400-1600'),('left','400-999'),('right','1000-1600')]:
 for impl,prefix in [('Broad',['java','-Xmx512m','-jar',str(jar)]),('Rust',[str(binary)])]:
  dest=out/(name+'.'+impl+'.g.vcf');cmd=prefix+['HaplotypeCaller','-R',str(ref),'-I',str(out/'reads.bam'),'-L',contig+':'+region,'-ERC','GVCF','--create-output-variant-index','false','-O',str(dest)]
  if impl=='Rust':cmd+=['--rust-experimental','true']
  q=subprocess.run(cmd,capture_output=True,text=True,env=os.environ|({'PATH':''} if impl=='Rust' else {}));(out/(name+'.'+impl+'.log')).write_text(q.stdout+q.stderr)
  run={'code':q.returncode,'output_exists':dest.exists(),'error':q.stderr.strip() if q.returncode else None};report['runs'][name+'.'+impl]=run;report['commands'][name+'.'+impl]=cmd
  if q.returncode:assert not dest.exists()
  else:
   run['rows']=[l for l in dest.read_text().splitlines() if not l.startswith('#')]
   with pysam.VariantFile(str(dest)) as v:assert len(list(v))==len(run['rows'])
  save();assert impl!='Broad' or q.returncode==0
whole=report['runs']['whole.Broad']['rows'];parts=report['runs']['left.Broad']['rows']+report['runs']['right.Broad']['rows']
variants=lambda rows:[l for l in rows if l.split('\t')[4]!='<NON_REF>']
assert [int(l.split('\t')[1]) for l in variants(whole)]==[s+1 for s in sites]
def coverage(rows):
 result={}
 for line in rows:
  c=line.split('\t');pos=int(c[1]);info=dict(x.split('=',1) for x in c[7].split(';') if '=' in x);end=int(info.get('END',pos))
  sig=(c[4],c[5],c[6],tuple(x for x in c[7].split(';') if not x.startswith('END=') and x!='.'),*c[8:])
  for coord in range(pos,end+1):
   assert coord not in result;result[coord]=sig
 return result
wc,pc=coverage(whole),coverage(parts)
report['whole_vs_partitions']={'variant_rows_equal':variants(whole)==variants(parts),'all_rows_equal':whole==parts,'row_counts':[len(whole),len(parts)],'per_position_fields_equal':wc==pc,'first_position_difference':next((k for k in sorted(wc.keys()|pc.keys()) if wc.get(k)!=pc.get(k)),None),'partition_boundary_rows':{name:[l for l in rows if int(l.split('\t')[1])<=1000 and int(dict(x.split('=',1) for x in l.split('\t')[7].split(';') if '=' in x).get('END',l.split('\t')[1]))>=999] for name,rows in [('whole',whole),('partitions',parts)]}}
report['rust_comparisons']={}
for name in ('whole','left','right'):
 rr=report['runs'][name+'.Rust'];br=report['runs'][name+'.Broad']
 if rr['code']==0:report['rust_comparisons'][name]={'equal':rr['rows']==br['rows'],'first_difference':next(({'row':i+1,'Rust':x,'Broad':y} for i,(x,y) in enumerate(zip(rr['rows'],br['rows'])) if x!=y),None),'counts':[len(rr['rows']),len(br['rows'])]}
assert report['whole_vs_partitions']['variant_rows_equal']
assert report['whole_vs_partitions']['per_position_fields_equal']
assert not report['whole_vs_partitions']['all_rows_equal']
assert set(wc)==set(range(400,1601))
expected={'whole':'ERROR: one joint assembly window required','left':'ERROR: quiet interval must contain every retained read completely','right':'ERROR: quiet interval must contain every retained read completely'}
for name,error in expected.items():
 assert report['runs'][name+'.Rust']['code']==2 and report['runs'][name+'.Rust']['error']==error and not report['runs'][name+'.Rust']['output_exists']
report['complete']=True;report['scope']='Differential complete; all three Rust requests rejected without output. No multi-window compatibility claimed.';save();print(json.dumps({'comparison':report['whole_vs_partitions'],'Rust':{n:v for n,v in report['runs'].items() if n.endswith('Rust')}},indent=2))
