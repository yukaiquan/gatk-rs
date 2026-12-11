"""Development quality/Caller differential; complete data differences remain explicit."""
import argparse, collections, hashlib, json, os, subprocess, time
from pathlib import Path
import pysam
p=argparse.ArgumentParser(description=__doc__)
for n in ('fixture','overlap-case','paired-case','quality-binary','caller-binary','binary','jar','output'): p.add_argument('--'+n,type=Path,required=True)
a=p.parse_args(); f=a.fixture.resolve(); old=a.overlap_case.resolve(); paired=a.paired_case.resolve(); out=a.output.resolve()
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
lock=json.loads((old/'results.json').read_text()); assert lock['complete'] and sha(a.jar)==lock['jar_sha256']
for c in ('agree','conflict'): assert sha(old/(c+'.bam'))==lock['cases'][c]['bam_sha256']
plock=json.loads((paired/'results.json').read_text());assert sha(paired/'paired.bam')==plock['inputs']['paired.bam'] and sha(f/'ref.fa')==plock['inputs']['ref.fa']
out.mkdir(exist_ok=False);start=time.monotonic();r={'complete':False,'commands':{},'cases':{},'binary_hashes':{n:sha(getattr(a,n)) for n in ('quality_binary','caller_binary','binary','jar')}}
def save():
 r['seconds']=time.monotonic()-start;(out/'results.json').write_text(json.dumps(r,indent=2)+'\n')
def run(name,cmd,rust=False):
 cmd=list(map(str,cmd));q=subprocess.run(cmd,text=True,capture_output=True,env=os.environ|({'PATH':''} if rust else {}));r['commands'][name]=cmd;(out/(name+'.log')).write_text(q.stdout+q.stderr);save();return q
for c in ('agree','conflict','variable-quality','nonoverlap'):
 src=paired/'paired.bam' if c=='nonoverlap' else old/(('agree' if c=='variable-quality' else c)+'.bam')
 with pysam.AlignmentFile(str(src)) as b: header=b.header;reads=list(b)
 if c=='variable-quality':
  for i,x in enumerate(reads): x.query_qualities=[(20,25,35,40)[(i+j)%4] for j in range(len(x.query_sequence))]
 bam=out/(c+'.bam')
 with pysam.AlignmentFile(str(bam),'wb',header=header) as b:
  for x in reads:b.write(x)
 pysam.index(str(bam));r['cases'][c]={'bam_sha256':sha(bam)};d=r['cases'][c]
 q=run(c+'-quality',[a.quality_binary.resolve(),bam,900,1400],True);assert q.returncode==0
 actual={}
 for line in q.stdout.splitlines():
  n,flag,pos,quals=line.split('\t');actual[(n,int(flag))]=list(map(int,quals.split(',')))
 # Check every quality against the source rule, using actual original input vectors.
 expected={(x.query_name,x.flag):list(x.query_qualities) for x in reads};groups=collections.defaultdict(list)
 for x in reads:groups[x.query_name].append(x)
 for pair in groups.values():
  l,z=sorted(pair,key=lambda x:x.reference_start);cap=int(round(-10*__import__('math').log10(1e-4)))//2
  for pos in range(z.reference_start,min(l.reference_end,z.reference_end)):
   i=pos-l.reference_start;j=pos-z.reference_start
   if l.query_sequence[i]==z.query_sequence[j]:
    expected[(l.query_name,l.flag)][i]=min(l.query_qualities[i],cap);expected[(z.query_name,z.flag)][j]=min(z.query_qualities[j],cap)
   else:expected[(l.query_name,l.flag)][i]=0;expected[(z.query_name,z.flag)][j]=0
 assert actual==expected;d['all_quality_vectors_match_rule']=True
 broad=out/(c+'.Broad.g.vcf');aligned=out/(c+'.aligned.bam');common=['HaplotypeCaller','-R',f/'ref.fa','-I',bam,'-L','artificialHigh:900-1400','-ERC','GVCF','--create-output-variant-index','false']
 q=run(c+'-Broad',['java','-Xmx512m','-jar',a.jar.resolve()]+common+['-O',broad,'--bam-output',aligned]);assert q.returncode==0
 # Compare actual Broad prepared site qualities, not inferred AD/DP counts.
 n=0
 with pysam.AlignmentFile(str(aligned)) as b:
  for x in b:
   key=(x.query_name,x.flag)
   if key not in actual:continue
   orig=next(t for t in reads if (t.query_name,t.flag)==key)
   for qp,rp in x.get_aligned_pairs(matches_only=True):
    if rp==1168:assert x.query_qualities[qp]==actual[key][rp-orig.reference_start];n+=1
 d['Broad_site_quality_observations_checked']=n;assert n==(30 if c=='nonoverlap' else 60)
 expected_rows=[l for l in broad.read_text().splitlines() if not l.startswith('#')];d['Broad_rows']=expected_rows
 q=run(c+'-kernel',[a.caller_binary.resolve(),bam,f/'ref.fa','artificialHigh:900-1400'],True);d['kernel_code']=q.returncode;d['kernel_error']=q.stderr;d['Rust_rows']=q.stdout.splitlines()
 if q.returncode==0:
  rows=d['Rust_rows'];d['all_rows_equal']=rows==expected_rows;d['differences']=[{'row':i+1,'Rust':x,'Broad':y} for i,(x,y) in enumerate(zip(rows,expected_rows)) if x!=y];d['row_counts']=[len(rows),len(expected_rows)]
  variants=lambda rs:[l for l in rs if l.split('\t')[4]!='<NON_REF>']
  d['variant_rows_equal']=variants(rows)==variants(expected_rows)
  if c in ('agree','conflict'):assert d['variant_rows_equal'] and d['all_rows_equal']
  if c=='nonoverlap':assert d['all_rows_equal']
 dest=out/(c+'.formal.g.vcf');q=run(c+'-formal',[a.binary.resolve()]+common+['--rust-experimental','true','-O',dest],True)
 assert q.returncode==0
 assert [l for l in dest.read_text().splitlines() if not l.startswith('#')]==expected_rows
 save()
r['complete']=True;save()
