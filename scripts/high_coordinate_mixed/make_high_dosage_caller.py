"""Independent artificial 2/6 dosage BAM; Broad is comparison-only."""
import argparse, hashlib, json, subprocess
from pathlib import Path
import pysam
p=argparse.ArgumentParser()
p.add_argument('--fixture',type=Path,required=True)
p.add_argument('--jar',type=Path,required=True)
p.add_argument('--output',type=Path,required=True)
a=p.parse_args(); base=a.fixture.resolve(); out=a.output.resolve()
def sha(path):
 with path.open('rb') as f: return hashlib.file_digest(f,'sha256').hexdigest()
for name,value in json.loads((base/'input-sha256.json').read_text()).items():
 assert sha(base/name)==value, name
assert sha(a.jar)=='882e180707e0e6887885853fc486fa54098620fe9a80bdcdaaa655c7e3861365'
out.mkdir(exist_ok=False)
shift=1<<29; sites=[shift+700,shift+1169]; sample='DOSE2'
header={'HD':{'VN':'1.6','SO':'coordinate'},'SQ':[{'SN':'artificialHigh','LN':shift+2000}],'RG':[{'ID':sample,'SM':sample,'PL':'ILLUMINA'}]}
with pysam.FastaFile(str(base/'ref.fa')) as ref, pysam.AlignmentFile(str(out/'DOSE2.bam'),'wb',header=header) as dst:
 for group,pos in enumerate(sites):
  for i in range(30):
   start=pos-69+i//3; seq=list(ref.fetch('artificialHigh',start,start+110)); offset=pos-1-start
   if i<10: seq[offset]=next(b for b in 'ACGT' if b!=seq[offset])
   r=pysam.AlignedSegment(); r.query_name=f'{sample}_{group}_{i}'; r.query_sequence=''.join(seq); r.flag=16 if i%2 else 0; r.reference_id=0; r.reference_start=start; r.mapping_quality=60; r.cigar=[(0,110)]; r.query_qualities=[40]*110; r.set_tag('RG',sample); dst.write(r)
pysam.index('-c',str(out/'DOSE2.bam'))
cmd=['java','-Xmx512m','-jar',str(a.jar.resolve()),'HaplotypeCaller','-R',str(base/'ref.fa'),'-I',str(out/'DOSE2.bam'),'-L',f'artificialHigh:{shift+400}-{shift+1400}','-ERC','GVCF','--sample-ploidy','6','-O',str(out/'broad.g.vcf'),'-OVI','false']
r=subprocess.run(cmd,capture_output=True,text=True); (out/'broad.log').write_text(r.stdout+r.stderr)
(out/'command.json').write_text(json.dumps(cmd,indent=2)+'\n'); assert r.returncode==0,r.stderr
rows=[x for x in (out/'broad.g.vcf').read_text().splitlines() if not x.startswith('#')]
variants=[x.split('\t') for x in rows if x.split('\t')[4]!='<NON_REF>']
assert [int(x[1]) for x in variants]==sites
assert all(x[9].split(':')[0]=='0/0/0/0/1/1' for x in variants)
(out/'manifest.json').write_text(json.dumps({'reference':json.loads((base/'input-sha256.json').read_text()),'files':{n:sha(out/n) for n in ['DOSE2.bam','DOSE2.bam.csi','broad.g.vcf']},'rows':len(rows),'variant_rows':['\t'.join(x) for x in variants],'reads':60,'alt_reads_per_site':10,'reference_reads_per_site':20},indent=2)+'\n')
print(json.dumps({'rows':len(rows),'variants':['\t'.join(x) for x in variants]}))
