#!/usr/bin/env python3
"""CSI actual bin/chunk growth and above-million full-hit interoperability."""
import argparse,gzip,hashlib,json,pathlib,struct,subprocess,sys
import pysam
R=pathlib.Path(__file__).resolve().parents[1];p=argparse.ArgumentParser();p.add_argument('--out',type=pathlib.Path,required=True);p.add_argument('--baseline',type=pathlib.Path,required=True);a=p.parse_args();O=a.out.resolve();O.mkdir(parents=True);B=a.baseline.resolve();E=R/'target/debug/gatkrs'
def stats(path):
 b=gzip.open(path,'rb').read();assert b[:4]==b'CSI\1';shift,depth,n=struct.unpack_from('<III',b,4);at=16+n;refs=struct.unpack_from('<I',b,at)[0];at+=4;bins=chunks=0
 for _ in range(refs):
  k=struct.unpack_from('<I',b,at)[0];at+=4;bins+=k
  for _ in range(k):
   count=struct.unpack_from('<I',b,at+12)[0];at+=16+16*count;chunks+=count
 return dict(bytes=len(b),bins=bins,chunks=chunks)
def run(src,dest,extra=()):
 m=O/(dest.name+'.json');q=subprocess.run([sys.executable,str(R/'scripts/measure_cli.py'),str(m),str(E),'IndexFeatureFile','-I',str(src),'-O',str(dest),*extra],capture_output=True,text=True);return q,json.loads(m.read_text())
# Cross-block long ID, repeated position, root-bin-crossing REF and sparse 1.5 Gbp tail.
src=O/'long.vcf.gz';extra=['big\t1073741814\troot\t'+'A'*20+'\tC\t30\tPASS\t.','big\t1500000000\t'+'x'*70000+'\tA\tC\t30\tPASS\t.','big\t1500000000\ttie\tA\tG\t30\tPASS\t.','big\t1500000001\tlast\tA\tC\t30\tPASS\t.']
with pysam.BGZFile(str(src),'wb') as out,gzip.open(B/'n1000001.vcf.gz','rb') as inp:
 for line in inp:out.write(line)
 for line in extra:out.write((line+'\n').encode())
index=O/'long.csi';q,metric=run(src,index,['--rust-index-format','CSI']);assert q.returncode==0,q.stderr
hts=O/'long.hts.csi';pysam.tabix_index(str(src),preset='vcf',csi=True,min_shift=14,index=str(hts))
regions=[(2**29-3,2**29+1),(800499995,800500005),(1073741823,1073741825),(1499999999,1500000002),(900000000,900000010),(0,1600000000)]
expected=[]
for b,e in regions:
 h=hashlib.sha256();n=0
 with gzip.open(src,'rt') as f:
  for line in f:
   if line.startswith('#'):continue
   fields=line.rstrip('\n').split('\t');start=int(fields[1])-1
   if start<e and start+len(fields[3])>b:h.update(line.encode());n+=1
 expected.append((n,h.hexdigest()))
for path in [index,hts]:
 with pysam.TabixFile(str(src),index=str(path)) as t:
  for (b,e),(n,digest) in zip(regions,expected):
   h=hashlib.sha256();count=0
   for line in t.fetch('big',b,e):h.update((line+'\n').encode());count+=1
   assert (count,h.hexdigest())==(n,digest),(path,b,e,count,n)
# Alternating leaf and parent bins creates a new chunk for every record.
fragmented=O/'fragmented.vcf.gz';header=b'##fileformat=VCFv4.2\n##contig=<ID=big,length=1600000000>\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n'
with pysam.BGZFile(str(fragmented),'wb') as f:
 f.write(header)
 for i in range(2000001):f.write(f'big\t800014336\t.\t{"A" if i%2==0 else "AA"}\tC\t30\tPASS\t.\n'.encode())
dest=O/'fragmented.csi';q,badmetric=run(fragmented,dest,['--rust-index-format','CSI']);assert q.returncode and 'structure budget' in badmetric['stderr'] and not dest.exists()
exact=O/'exact-chunks.vcf.gz'
with pysam.BGZFile(str(exact),'wb') as out,gzip.open(fragmented,'rb') as inp:
 count=0
 for line in inp:
  if not line.startswith(b'#'):
   if count==2000000:break
   count+=1
  out.write(line)
exact_index=O/'exact-chunks.csi';q,exactmetric=run(exact,exact_index,['--rust-index-format','CSI']);assert q.returncode==0,q.stderr
assert stats(exact_index)['chunks']==2000000
h=hashlib.sha256();count=0
with pysam.TabixFile(str(exact),index=str(exact_index)) as t:
 for line in t.fetch('big',800014335,800014337):h.update((line+'\n').encode());count+=1
expected_exact=hashlib.sha256()
for i in range(2000000):expected_exact.update(f'big\t800014336\t.\t{"A" if i%2==0 else "AA"}\tC\t30\tPASS\t.\n'.encode())
assert count==2000000 and h.digest()==expected_exact.digest()

# Default TBI record boundary remains, using ordinary low-coordinate duplicates.
low=O/'low.vcf.gz'
with pysam.BGZFile(str(low),'wb') as f:
 f.write(header)
 for _ in range(1000001):f.write(b'big\t1\t.\tA\tC\t30\tPASS\t.\n')
q,tbi=run(low,O/'low.tbi');assert q.returncode and 'one million' in tbi['stderr'] and not (O/'low.tbi').exists()
# Late malformed input after the old gate is still rejected, never published.
bad=O/'late.vcf.gz'
with pysam.BGZFile(str(bad),'wb') as out,gzip.open(src,'rb') as inp:
 for line in inp:out.write(line)
 out.write(b'big\tbad\t.\tA\tC\t30\tPASS\t.\n')
q,late=run(bad,O/'late.csi',['--rust-index-format','CSI']);assert q.returncode and not (O/'late.csi').exists()
assert not list(O.glob('.gatk-*'))
(O/'results.json').write_text(json.dumps({'accepted_records':1000005,'structure':stats(index),'measurements':metric,'queries':[{'range':r,'hits':x[0],'sha256':x[1]} for r,x in zip(regions,expected)],'exact_chunk_boundary':{'records':2000000,'structure':stats(exact_index),'measurements':exactmetric,'full_hits_sha256':h.hexdigest()},'fragmented_records':2000001,'fragmented_rejection':badmetric,'default_TBI_rejection':tbi,'late_error':late,'no_temporaries':True},indent=2)+'\n');print('PASS structure budget, full-contig CSI hits, fragmentation and TBI/late-error protection')
