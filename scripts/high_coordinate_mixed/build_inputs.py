"""Artificial contig and alignments; does not read or reproduce any organism."""
from pathlib import Path
import argparse, random
import pysam
p=argparse.ArgumentParser(description=__doc__)
p.add_argument("--workdir",type=Path,required=True)
p.add_argument("--anchor",type=int,default=536871168)
p.add_argument("--length",type=int,default=536872000)
p.add_argument("--acgt-padding",action="store_true",help="Deterministic nonorganism padding for the small-reference gate")
a=p.parse_args()
if not 600 <= a.anchor <= a.length-600: p.error("anchor requires 600 bases of context on both sides")
d=a.workdir.resolve()/"fixture"
d.mkdir(exist_ok=False)
length=a.length
anchor=a.anchor
snp=anchor+1
start=anchor-480
rng=random.Random(61030)
region="".join(rng.choices("ACGT",k=960))
def base(pos):
    return region[pos-start]
def ref(lo,hi):
    return region[lo-start:hi-start]
with (d/"ref.fa").open("wb") as f:
    f.write(b">artificialHigh\n")
    padding=("ACGT"*20 if a.acgt_padding else "N"*80)
    pad=padding.encode()+b"\n"
    left=start//80
    right=(start+len(region)+79)//80
    width=80
    for a in range(0,left,32768):
        f.write(pad*min(32768,left-a))
    for l in range(left,right):
        lo=l*80
        f.write(("".join(base(i) if start<=i<start+len(region) else padding[i%80] for i in range(lo,lo+80))+"\n").encode())
    for a in range(right,length//80,32768):
        f.write(pad*min(32768,length//80-a))
    if length%80:f.write(padding[:length%80].encode()+b"\n")
pysam.faidx(str(d/"ref.fa"))
(d/"ref.dict").write_text(f"@HD\tVN:1.6\tSO:unsorted\n@SQ\tSN:artificialHigh\tLN:{length}\n")
alt=next(x for x in "ACGT" if x!=base(snp-1))
for scenario, roles in {"first":[(6,"del"),(2,"snp"),(4,"gap")],"second":[(4,"del"),(6,"snp"),(2,"ref")]}.items():
    (d/scenario).mkdir()
    for name,(ploidy,role) in zip("ABC",roles):
        p=d/scenario/(name+".bam")
        header={"HD":{"VN":"1.6","SO":"coordinate"},"SQ":[{"SN":"artificialHigh","LN":length}],"RG":[{"ID":name,"SM":name,"PL":"ILLUMINA","LB":"artificial","PU":name}]}
        with pysam.AlignmentFile(str(p),"wb",header=header) as o:
            for i in range(30):
                lo=(anchor-68 if role!="gap" else anchor-170)+i//3
                n=110
                aligned=ref(lo,lo+n)
                cigar=[(0,n)]
                if i%2==0 and role=="del":
                    k=anchor-lo
                    aligned=ref(lo,anchor)+ref(anchor+3,lo+n+3)
                    cigar=[(0,k),(2,3),(0,n-k)]
                elif i%2==0 and role=="snp":
                    k=snp-1-lo
                    aligned=aligned[:k]+alt+aligned[k+1:]
                a=pysam.AlignedSegment(o.header)
                a.query_name=f"{name}.{i}"
                a.flag=16 if i%4>=2 else 0
                a.reference_id=0
                a.reference_start=lo
                a.mapping_quality=60
                a.query_sequence=aligned
                a.query_qualities=[39]*n
                a.cigartuples=cigar
                a.set_tag("RG",name)
                o.write(a)
        pysam.index("-c",str(p))
print(anchor,snp,base(anchor-1),base(anchor),base(anchor+1),base(anchor+2),alt)
