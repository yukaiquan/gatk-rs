"""New deterministic nonpathogenic artificial two-SNP BAMs; no gVCF synthesis."""
import argparse,hashlib,json,subprocess,random,shutil
from pathlib import Path
import pysam
p=argparse.ArgumentParser();p.add_argument('--jar',type=Path,required=True);p.add_argument('--output',type=Path,required=True);a=p.parse_args();out=a.output.resolve();base=out
def sha(p):
 with p.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
assert sha(a.jar)=='882e180707e0e6887885853fc486fa54098620fe9a80bdcdaaa655c7e3861365'
assert shutil.disk_usage(out.parent).free>2_000_000_000
out.mkdir(exist_ok=False);shift=1<<29
rng=random.Random(87405);local=''.join(rng.choice('ACGT') for _ in range(2000)).encode()
assert len(set(local[i:i+15] for i in range(len(local)-14)))==len(local)-14
md5=hashlib.md5()
with (out/'ref.fa').open('wb') as f:
 f.write(b'>artificialHigh\n');full=shift//80;block=(b'ACGT'*20+b'\n')*32768
 for i in range(0,full,32768):
  n=min(32768,full-i);f.write(block[:81*n]);md5.update((b'ACGT'*20)*n)
 tail=b'ACGT'*(shift%80//4)+local
 for i in range(0,len(tail),80):chunk=tail[i:i+80];f.write(chunk+b'\n');md5.update(chunk)
pysam.faidx(str(out/'ref.fa'))
(out/'ref.dict').write_text(f'@HD\tVN:1.6\tSO:unsorted\n@SQ\tSN:artificialHigh\tLN:{shift+2000}\tM5:{md5.hexdigest()}\n')
sites=[shift+700,shift+1169];region=f'artificialHigh:{shift+400}-{shift+1400}';commands=[]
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
full_rows=[l for l in (out/'TWO-full.g.vcf').read_text().splitlines() if not l.startswith('#')]
actual=[int(l.split('\t')[1]) for l in full_rows if l.split('\t')[4]!='<NON_REF>']
(out/'oracle-gate.json').write_text(json.dumps({'seed':87405,'local_15mers_unique':True,'requested_sites':sites,'actual_variant_positions':actual,'full_rows':len(full_rows),'two_SNP_gate':actual==sites},indent=2)+'\n')
(out/'input-sha256.json').write_text(json.dumps({n:sha(out/n) for n in ['ref.fa','ref.fa.fai','ref.dict']},indent=2)+'\n')
(out/'commands.json').write_text(json.dumps(commands,indent=2)+'\n');(out/'sha256.json').write_text(json.dumps({f.name:sha(f) for f in out.iterdir() if f.suffix in ['.bam','.csi','.vcf']},indent=2)+'\n')
assert actual==sites,'Broad did not emit both SNPs; stop before Rust'
print(json.dumps({'sites':sites,'interval':region,'reads_per_sample':60,'BQ':40,'MQ':60,'ALT_support_per_SNP':15,'reference_support_per_SNP':15,'shared_read_between_sites':False}))
