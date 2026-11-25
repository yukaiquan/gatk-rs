#!/usr/bin/env python3
"""Synthetic-only CSI construction interoperability, using isolated pysam/HTSlib."""
import argparse, concurrent.futures, gzip, hashlib, json, pathlib, resource, signal, struct, subprocess, sys
import pysam
from bam_fixtures import bgzf
R=pathlib.Path(__file__).resolve().parents[1]
p=argparse.ArgumentParser();p.add_argument('--out',type=pathlib.Path,required=True);a=p.parse_args();O=a.out.resolve();O.mkdir(parents=True)
E=R/'target/debug/gatk-rust';J=['java','-XX:-UsePerfData','-Xmx256m','-jar',str(R/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar')]
assert pysam.__version__=='0.23.3' and pysam.__samtools_version__=='1.21'
assert hashlib.file_digest(open(J[-1],'rb'),'sha256').hexdigest()==json.loads((R/'docs/upstream-lock.json').read_text())['local_jar_sha256']
def rust(src,out=None,extra=(),limit=None):
 def bound():
  signal.signal(signal.SIGXFSZ,signal.SIG_IGN);resource.setrlimit(resource.RLIMIT_FSIZE,(limit,limit))
 return subprocess.run([str(E),'IndexFeatureFile','-I',str(src),*(['-O',str(out)] if out else []),*extra],capture_output=True,text=True,env={'PATH':''},preexec_fn=bound if limit is not None else None)
def make(name,rows,chunk=40000):
 s=O/(name+'.vcf.gz');h='##fileformat=VCFv4.2\n##contig=<ID=oatA,length=2147483647>\n##contig=<ID=oatB,length=1000000000>\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n';s.write_bytes(bgzf((h+'\n'.join(rows)+'\n').encode(),chunk));return s

def row(c,p,id='.',ref='A',info='.'):
 return f'{c}\t{p}\t{id}\t{ref}\tC\t30\tPASS\t{info}'
rows=[row('oatA',1),row('oatA',16380,'span','A'*40),row('oatA',16384),row('oatA',16385),row('oatA',131060,'parent','A'*100000),row('oatA',131072),row('oatA',131072,'same'),row('oatA',2**29-10,'root-bin','A'*20),row('oatA',2**29-1),row('oatA',2**29),row('oatA',2**29+1,'cross-block-'+'x'*70000),row('oatA',800000000),row('oatA',1000000000),row('oatA',2147483647),row('oatB',750000000)]
s=make('long',rows);hts=str(s)+'.hts.csi';native=str(s)+'.csi';pysam.tabix_index(str(s),preset='vcf',csi=True,min_shift=14,index=hts)
q=rust(s,extra=['--rust-index-format','CSI']);assert q.returncode==0,q.stderr
raw=gzip.open(native,'rb').read();assert raw[:4]==b'CSI\1' and struct.unpack_from('<ii',raw,4)==(14,6)
queries=[('oatA',0,1),('oatA',10,20),('oatA',16383,16385),('oatA',131071,131073),('oatA',200000,200001),('oatA',2**29-2,2**29+2),('oatA',799999999,800000001),('oatA',999999999,1000000001),('oatA',2147483646,2147483647),('oatB',749999999,750000001),('oatB',1,100)]
query_reports=[]
for c,b,e in queries:
 expected=[r for r in rows if (f:=r.split('\t'))[0]==c and int(f[1])-1<e and int(f[1])-1+len(f[3])>b]
 results=[]
 for index in [hts,native]:
  with pysam.TabixFile(str(s),index=index) as t:results.append(list(t.fetch(c,b,e)))
 assert results[0]==results[1]==expected,(c,b,e)
 query_reports.append({'region':[c,b,e],'records':len(expected),'sha256':hashlib.sha256('\n'.join(expected).encode()).hexdigest()})
# Original behavior must be tested with only the standard CSI sidecar.
original=[]
for name,src in [('long',s),('low',make('low',[row('oatA',123)]))]:
 if name=='low':pysam.tabix_index(str(src),preset='vcf',csi=True,min_shift=14)
 for tool,args in [('CountVariants',['-V',str(src)]),('CountVariants-region',['-V',str(src),'-L','oatA:1-1000000000']),('IndexFeatureFile',['-I',str(src)]),('IndexFeatureFile-explicit-csi',['-I',str(src),'-O',str(O/(name+'.requested.csi'))])]:
  q=subprocess.run(J+[tool.split('-')[0],*args],capture_output=True,text=True);log=q.stdout+q.stderr;(O/(name+'-'+tool+'.log')).write_text(log)
  expected=0 if name=='low' and tool=='IndexFeatureFile' else 3 if name=='long' and tool=='IndexFeatureFile' else 2
  assert q.returncode==expected,(name,tool,q.returncode,log)
  original.append({'case':name,'tool':tool,'exit':q.returncode,'diagnostic':next((line for line in log.splitlines() if 'A USER ERROR' in line or 'Exception:' in line),'success')})
 assert not pathlib.Path(str(src)+'.tbi').exists() if name=='long' else pathlib.Path(str(src)+'.tbi').exists()
# Independent HTSlib creation contract: ordinary TBI succeeds, long TBI fails.
hts_tbi=[]
for name,src in [('low',O/'low.vcf.gz'),('long',s)]:
 try:
  pysam.tabix_index(str(src),preset='vcf',csi=False,index=str(O/(name+'.hts.tbi')))
  success=True
 except OSError: success=False
 assert success==(name=='low');hts_tbi.append({'case':name,'success':success})
with pysam.TabixFile(str(O/'low.vcf.gz'),index=str(O/'low.vcf.gz.csi')) as t:assert list(t.fetch('oatA',122,123))==[row('oatA',123)]
# TBI remains default; low index semantics preserved and long default refuses.
low=O/'low.vcf.gz';native_tbi=O/'low.native.tbi';q=rust(low,native_tbi);assert q.returncode==0,q.stderr
with pysam.TabixFile(str(low),index=str(native_tbi)) as t:assert list(t.fetch('oatA',122,123))==[row('oatA',123)]
q=rust(s,O/'long.tbi');assert q.returncode and not (O/'long.tbi').exists()
# Corruption, late order errors, disjoint contigs, unsupported coordinate and output contract.
failures=[]
for name,src in [('late-order',make('late-order',rows+[row('oatB',1)])),('disjoint',make('disjoint',rows+[row('oatA',1)])),('coordinate',make('coordinate',[row('oatA',2147483648)])),('late-end',make('late-end',rows+[row('oatB',800000000,info='END=2')]))]:
 out=O/(name+'.csi');q=rust(src,out,['--rust-index-format','CSI']);assert q.returncode and not out.exists();failures.append(name)
bad=O/'crc.vcf.gz';data=bytearray(s.read_bytes());data[-8]^=1;bad.write_bytes(data);out=O/'crc.csi';q=rust(bad,out,['--rust-index-format','CSI']);assert q.returncode and not out.exists();failures.append('terminal-crc')
for name,opts in [('suffix',[]),('duplicate',['--rust-index-format','CSI','--rust-index-format','CSI']),('format',['--rust-index-format','bad'])]:
 out=O/(name+'.csi');q=rust(s,out,opts);assert q.returncode and not out.exists();failures.append(name)
# Race and ordinary file-size failure clean up, never replace output.
race=O/'race.csi'
with concurrent.futures.ThreadPoolExecutor(2) as pool:rs=list(pool.map(lambda _:rust(s,race,['--rust-index-format','CSI']),range(2)))
assert sorted(q.returncode==0 for q in rs)==[False,True];before=race.read_bytes();q=rust(s,race,['--rust-index-format','CSI']);assert q.returncode and race.read_bytes()==before
fail=O/'write-fail.csi';q=rust(s,fail,['--rust-index-format','CSI'],0);assert q.returncode and not fail.exists()
# Sparse stress: no dense coordinate-sized linear array. Only index state grows.
stress=make('sparse',[row('oatA',1+i*50000) for i in range(30000)])
q=rust(stress,extra=['--rust-index-format','CSI']);assert q.returncode==0,q.stderr
with pysam.TabixFile(str(stress),index=str(stress)+'.csi') as t:assert list(t.fetch('oatA',1499950000,1499950001))==[row('oatA',1499950001)]
# Force failure during index output (snapshot fits; compressed index does not).
limit=stress.stat().st_size+64
assert pathlib.Path(str(stress)+'.csi').stat().st_size>limit
failed=O/'index-write-fail.csi';q=rust(stress,failed,['--rust-index-format','CSI'],limit)
assert q.returncode and 'File too large' in q.stderr and not failed.exists()
empty=O/'empty.vcf.gz';empty.write_bytes(bgzf(b'##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n'))
q=rust(empty,extra=['--rust-index-format','CSI']);assert q.returncode==0,q.stderr
with pysam.TabixFile(str(empty),index=str(empty)+'.csi') as t:assert t.contigs==[] and list(t.fetch())==[]
# Many sparse empty/hit windows, independently calculated expected rows.
with pysam.TabixFile(str(stress),index=str(stress)+'.csi') as t:
 for i in range(0,30000,137):
  b=i*50000
  assert list(t.fetch('oatA',b,b+1))==[row('oatA',b+1)]
  assert list(t.fetch('oatA',b+1,b+1000))==[]
assert not list(O.glob('.gatk-*'))
(O/'results.json').write_text(json.dumps({'oracle':'pysam 0.23.3 / HTSlib samtools 1.21','geometry':[14,6],'queries':query_reports,'original':original,'htslib_tbi_creation':hts_tbi,'refusals':failures,'race_one_winner':True,'existing_preserved':True,'SIGXFSZ_snapshot_failure_clean':True,'SIGXFSZ_index_failure_clean':True,'empty_index_readable':True,'sparse_hit_empty_queries':2*len(range(0,30000,137)),'sparse_records':30000,'sparse_source_bytes':stress.stat().st_size,'sparse_index_bytes':pathlib.Path(str(stress)+'.csi').stat().st_size},indent=2)+'\n')
print('PASS CSI queries, long sparse contigs, original behavior and failure protection')
