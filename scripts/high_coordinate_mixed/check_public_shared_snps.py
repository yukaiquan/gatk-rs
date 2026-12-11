"""One shared-read two-SNP artificial differential; preserves formal single-SNP guard."""
import argparse,hashlib,json,os,subprocess,time
from pathlib import Path
import pysam
p=argparse.ArgumentParser(description=__doc__)
for name in ('fixture','binary','jar','output'):p.add_argument('--'+name,type=Path,required=True)
p.add_argument("--trans-control", action="store_true")
p.add_argument("--unlinked-control", action="store_true")
a=p.parse_args();assert not (a.trans_control and a.unlinked_control);f=a.fixture.resolve();binary=a.binary.resolve();jar=a.jar.resolve();out=a.output.resolve()
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
locks=json.loads(Path(__file__).with_name('caller-cold-sha256.json').read_text())
for name,digest in locks['inputs'].items():assert sha(f/name)==digest
assert sha(jar)=='882e180707e0e6887885853fc486fa54098620fe9a80bdcdaaa655c7e3861365'
out.mkdir(exist_ok=False);start=time.monotonic()
with pysam.AlignmentFile(str(f/'A.bam'),'rb') as src,pysam.FastaFile(str(f/'ref.fa')) as ref:
 reads=list(src);events=set()
 for r in reads:
  assert r.cigartuples==[(0,r.query_length)] and r.flag in (0,16)
  events.update((r.reference_name,r.reference_start+i,b,q) for i,(b,q) in enumerate(zip(ref.fetch(r.reference_name,r.reference_start,r.reference_end),r.query_sequence)) if b!=q)
 assert len(events)==1
 contig,p1,ref1,alt1=events.pop();p2=p1+10;ref2=ref.fetch(contig,p2,p2+1);alt2=next(b for b in 'ACGT' if b!=ref2);counts={'REF_REF':0,'ALT_ALT':0,'ALT_REF':0,'REF_ALT':0}
 seen=[0,0]
 with pysam.AlignmentFile(str(out/'shared.bam'),'wb',header=src.header) as dst:
  for r in reads:
   assert r.reference_start<=p1<p2<r.reference_end
   seq=list(r.query_sequence);qual=r.query_qualities
   assert seq[p2-r.reference_start]==ref2
   first_alt=seq[p1-r.reference_start]==alt1
   assert first_alt or seq[p1-r.reference_start]==ref1
   second_alt=(seen[int(first_alt)]%2==0) if a.unlinked_control else (not first_alt if a.trans_control else first_alt)
   seen[int(first_alt)]+=1
   if second_alt:seq[p2-r.reference_start]=alt2
   counts[('ALT' if first_alt else 'REF')+'_'+('ALT' if second_alt else 'REF')]+=1
   r.query_sequence=''.join(seq);r.query_qualities=qual
   # Avoid stale optional alignment-derived tags if a source fixture gains them.
   for tag in ('MD','NM'):
    if r.has_tag(tag):r.set_tag(tag,None)
   dst.write(r)
pysam.index(str(out/'shared.bam'))
r={'trans_control':a.trans_control,'unlinked_control':a.unlinked_control,'events_1based':[[contig,p1+1,ref1,alt1],[contig,p2+1,ref2,alt2]],'shared_read_counts':counts,'input_sha256':{n:sha(out/n) for n in ('shared.bam','shared.bam.bai')},'binary_sha256':sha(binary),'commands':{},'runs':{}}
common=['HaplotypeCaller','-R',str(f/'ref.fa'),'-I',str(out/'shared.bam'),'-L',contig+':900-1400','-ERC','GVCF','--create-output-variant-index','false']
for impl,prefix,extra in [('Broad',['java','-Xmx512m','-jar',str(jar)],[]),('Rust',[str(binary)],['--rust-experimental','true'])]:
 target=out/(impl+'.g.vcf');cmd=prefix+common+extra+['-O',str(target)];r['commands'][impl]=cmd
 q=subprocess.run(cmd,capture_output=True,text=True,env=os.environ|({'PATH':''} if impl=='Rust' else {}));(out/(impl+'.log')).write_text(q.stdout+q.stderr)
 result={'status':q.returncode,'output_exists':target.exists(),'error':q.stderr if q.returncode else None};r['runs'][impl]=result
 if q.returncode==0:
  result['rows']=[x for x in target.read_text().splitlines() if not x.startswith('#')]
  with pysam.VariantFile(str(target)) as v:result['htslib_records']=sum(1 for _ in v)
 else:assert not target.exists()
r['seconds']=time.monotonic()-start;(out/'results.json').write_text(json.dumps(r,indent=2)+'\n')
print(json.dumps({k:v for k,v in r.items() if k not in ('commands','runs')}));print(json.dumps(r['runs']))
assert r['runs']['Broad']['status']==0
assert r['runs']['Rust']['status']==2 and not r['runs']['Rust']['output_exists']
assert r['runs']['Rust']['error'].strip()=='ERROR: one isolated SNP required'
variants=[x.split('\t') for x in r['runs']['Broad']['rows'] if x.split('\t')[4]!='<NON_REF>']
assert [int(x[1]) for x in variants]==[p1+1,p2+1], 'retain actual oracle if Broad does not emit two SNPs'

if not a.trans_control and not a.unlinked_control:
 assert hashlib.sha256(("\n".join(r["runs"]["Broad"]["rows"])+"\n").encode()).hexdigest()=='8ccf69eb3e0a652600bb184d44cecb1421d62dcafaaac12c6a8b0e3775d6d95b', "independent Broad data rows changed"

elif a.trans_control:
 assert hashlib.sha256(("\n".join(r["runs"]["Broad"]["rows"])+"\n").encode()).hexdigest()=='7a6fd9487cabdc348e3fd9ffd93845f9a0a58a173b234babb5cbab4d64e4677d'

elif a.unlinked_control:
 assert hashlib.sha256(("\n".join(r["runs"]["Broad"]["rows"])+"\n").encode()).hexdigest()=='759daae5d2290f38b883ca809aa038b69dd14a9c014084bf3c47f59ea8b7e9ab'
