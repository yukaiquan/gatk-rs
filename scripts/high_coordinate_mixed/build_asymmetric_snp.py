"""Artificial strand-count contrast; preserves aligned bases, quality and geometry."""
import argparse
import hashlib
import json
from pathlib import Path
import pysam
p=argparse.ArgumentParser(description=__doc__)
p.add_argument('--fixture',type=Path,required=True)
p.add_argument('--output',type=Path,required=True)
a=p.parse_args();f=a.fixture.resolve();out=a.output.resolve()
locks=json.loads(Path(__file__).with_name('caller-cold-sha256.json').read_text())
for name,digest in locks['inputs'].items():
    assert hashlib.sha256((f/name).read_bytes()).hexdigest()==digest,name
out.mkdir(exist_ok=False)
with pysam.AlignmentFile(str(f/'A.bam'),'rb') as src,pysam.FastaFile(str(f/'ref.fa')) as ref:
    records=list(src);events=set()
    for r in records:
        assert r.cigartuples==[(0,r.query_length)] and r.flag in (0,16)
        bases=ref.fetch(r.reference_name,r.reference_start,r.reference_end)
        events.update((r.reference_name,r.reference_start+i,b,q) for i,(b,q) in enumerate(zip(bases,r.query_sequence)) if b!=q)
    assert len(events)==1
    contig,pos,reference,alt=events.pop();seen=[0,0];before=[0]*4;after=[0]*4
    with pysam.AlignmentFile(str(out/'A.bam'),'wb',header=src.header) as dst:
        for r in records:
            base=r.query_sequence[pos-r.reference_start];assert base in (reference,alt)
            allele=int(base==alt);before[2*allele+int(bool(r.flag&16))]+=1
            r.flag=0 if seen[allele] < (3 if allele==0 else 10) else 16
            seen[allele]+=1;after[2*allele+int(bool(r.flag&16))]+=1;dst.write(r)
    assert seen==[15,15] and after==[3,12,10,5]
pysam.index(str(out/'A.bam'))
r={'contig':contig,'position':pos+1,'reference':reference,'alt':alt,'old_REFf_REFr_ALT_f_ALT_r':before,'new_REFf_REFr_ALT_f_ALT_r':after,'hashes':{p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in [out/'A.bam',out/'A.bam.bai']}}
(out/'manifest.json').write_text(json.dumps(r,indent=2)+'\n');print(json.dumps(r))
