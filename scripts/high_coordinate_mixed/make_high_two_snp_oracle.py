"""New deterministic nonpathogenic artificial two-SNP BAMs; no gVCF synthesis."""
import argparse,hashlib,json,subprocess
from pathlib import Path
import pysam
p=argparse.ArgumentParser();p.add_argument('--baseline',type=Path,required=True);p.add_argument('--jar',type=Path,required=True);p.add_argument('--output',type=Path,required=True);a=p.parse_args();base=a.baseline.resolve();out=a.output.resolve()
def sha(p):
 with p.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
for n,h in json.loads((base/'input-sha256.json').read_text()).items():assert sha(base/n)==h
assert sha(a.jar)=='882e180707e0e6887885853fc486fa54098620fe9a80bdcdaaa655c7e3861365'
out.mkdir(exist_ok=False);shift=1<<29;sites=[shift+700,shift+1169];region=f'artificialHigh:{shift+400}-{shift+1400}';commands=[]
with pysam.FastaFile(str(base/'ref.fa')) as ref:
 for sample in ['TWO','REF']:
  header={'HD':{'VN':'1.6','SO':'coordinate'},'SQ':[{'SN':'artificialHigh','LN':shift+2000}],'RG':[{'ID':sample,'SM':sample,'PL':'ILLUMINA'}]}
  with pysam.AlignmentFile(str(out/(sample+'.bam')),'wb',header=header) as dst:
   for group,pos in enumerate(sites):
    for i in range(30):
     start=pos-69+i//3;seq=list(ref.fetch('artificialHigh',start,start+110));offset=pos-1-start
     if sample=='TWO' and i<15:seq[offset]=next(b for b in 'ACGT' if b!=seq[offset])
     r=pysam.AlignedSegment();r.query_name=f'{sample}_{group}_{i}';r.query_sequence=''.join(seq);r.flag=16 if i%2 else 0;r.reference_id=0;r.reference_start=start;r.mapping_quality=60;r.cigar=[(0,110)];r.query_qualities=[40]*110;r.set_tag('RG',sample);dst.write(r)
  pysam.index('-c',str(out/(sample+'.bam')))
  # Full continuous request and independent per-locus requests, all from the same raw BAM.
  for label,interval in [('full',region)]+[(f'site{i}',f'artificialHigh:{pos-120}-{pos+120}') for i,pos in enumerate(sites)]:
   cmd=['java','-Xmx512m','-jar',str(a.jar.resolve()),'HaplotypeCaller','-R',str(base/'ref.fa'),'-I',str(out/(sample+'.bam')),'-L',interval,'-ERC','GVCF','--sample-ploidy','6','-O',str(out/(sample+'-'+label+'.g.vcf')),'-OVI','false'];commands.append(cmd);r=subprocess.run(cmd,capture_output=True,text=True);(out/(sample+'-'+label+'.log')).write_text(r.stdout+r.stderr);assert r.returncode==0,r.stderr
(out/'commands.json').write_text(json.dumps(commands,indent=2)+'\n');(out/'sha256.json').write_text(json.dumps({f.name:sha(f) for f in out.iterdir() if f.suffix in ['.bam','.csi','.vcf']},indent=2)+'\n')
print(json.dumps({'sites':sites,'interval':region,'reads_per_sample':60,'BQ':40,'MQ':60,'ALT_support_per_SNP':15,'reference_support_per_SNP':15,'shared_read_between_sites':False}))
