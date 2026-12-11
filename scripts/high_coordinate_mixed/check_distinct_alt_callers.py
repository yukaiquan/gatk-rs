"""Two independent artificial diploid Caller products and Broad multiallelic oracle."""
import argparse,gzip,hashlib,json,os,random,subprocess
from pathlib import Path
import pysam
p=argparse.ArgumentParser()
for n in ('jar','binary','output'):p.add_argument('--'+n,type=Path,required=True)
a=p.parse_args();out=a.output.resolve();out.mkdir(exist_ok=False)
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
assert sha(a.jar)=='882e180707e0e6887885853fc486fa54098620fe9a80bdcdaaa655c7e3861365'
rng=random.Random(87405);seq=''.join(rng.choice('ACGT') for _ in range(2000));assert len({seq[i:i+15] for i in range(1986)})==1986
(out/'ref.fa').write_text('>artificialLow\n'+'\n'.join(seq[i:i+80] for i in range(0,len(seq),80))+'\n');pysam.faidx(str(out/'ref.fa'));(out/'ref.dict').write_text('@HD\tVN:1.6\tSO:unsorted\n@SQ\tSN:artificialLow\tLN:2000\tM5:'+hashlib.md5(seq.encode()).hexdigest()+'\n')
pos=1169;alts=[b for b in 'ACGT' if b!=seq[pos-1]][:2];commands=[]
def run(cmd,label,rust=False):
 commands.append(cmd);r=subprocess.run(cmd,capture_output=True,text=True,env=os.environ|({'PATH':''} if rust else {}));(out/(label+'.log')).write_text(r.stdout+r.stderr);return r
rows=lambda path:[x for x in path.read_text().splitlines() if not x.startswith('#')]
callers=[]
for sample,alt in zip(['ALT1','ALT2'],alts):
 header={'HD':{'VN':'1.6','SO':'coordinate'},'SQ':[{'SN':'artificialLow','LN':2000}],'RG':[{'ID':sample,'SM':sample,'PL':'ILLUMINA'}]}
 with pysam.AlignmentFile(str(out/(sample+'.bam')),'wb',header=header) as dst:
  for i in range(30):
   start=pos-69+i//3;bases=list(seq[start:start+110])
   if i<15:bases[pos-1-start]=alt
   r=pysam.AlignedSegment();r.query_name=f'{sample}_{i}';r.query_sequence=''.join(bases);r.flag=16 if i%2 else 0;r.reference_id=0;r.reference_start=start;r.mapping_quality=60;r.cigar=[(0,110)];r.query_qualities=[40]*110;r.set_tag('RG',sample);dst.write(r)
 pysam.index(str(out/(sample+'.bam')))
 cmd=['java','-Xmx512m','-jar',str(a.jar.resolve()),'HaplotypeCaller','-R',str(out/'ref.fa'),'-I',str(out/(sample+'.bam')),'-L','artificialLow:900-1400','-ERC','GVCF','-O',str(out/(sample+'.broad.g.vcf')),'-OVI','false'];r=run(cmd,sample+'-broad');assert r.returncode==0,r.stderr
 cmd=[str(a.binary.resolve()),'HaplotypeCaller','--rust-experimental','true','-R',str(out/'ref.fa'),'-I',str(out/(sample+'.bam')),'-L','artificialLow:900-1400','-ERC','GVCF','-O',str(out/(sample+'.rust.g.vcf')),'--create-output-variant-index','false'];r=run(cmd,sample+'-rust',True);assert r.returncode==0,r.stderr
 actual=rows(out/(sample+'.rust.g.vcf'));expected=rows(out/(sample+'.broad.g.vcf'));diff=[(x,y) for x,y in zip(actual,expected) if x!=y];(out/(sample+'.diff.json')).write_text(json.dumps(diff,indent=2)+'\n');assert len(actual)==len(expected) and not diff
 with pysam.VariantFile(str(out/(sample+'.rust.g.vcf'))) as h:assert len(list(h))==len(actual)
 variant=[x for x in actual if x.split('\t')[4]!='<NON_REF>'];assert len(variant)==1 and variant[0].split('\t')[4]==alt+',<NON_REF>'
 old=sha(out/(sample+'.rust.g.vcf'));r=run(cmd,sample+'-exists',True);assert r.returncode!=0 and old==sha(out/(sample+'.rust.g.vcf'))
 bad=cmd.copy();bad[bad.index('-L')+1]='artificialLow:1145-1190';bad[bad.index('-O')+1]=str(out/(sample+'.absent.g.vcf'));r=run(bad,sample+'-boundary',True);assert r.returncode!=0 and not Path(bad[bad.index('-O')+1]).exists()
 callers.append({'sample':sample,'rows':len(actual),'variant':variant[0],'all_rows_byte_equal':True})
oracles=[]
for order in [('ALT1','ALT2'),('ALT2','ALT1')]:
 label='-'.join(order);merged=out/(label+'.broad.g.vcf');cmd=['java','-Xmx512m','-jar',str(a.jar.resolve()),'CombineGVCFs','-R',str(out/'ref.fa')]+sum([['-V',str(out/(s+'.broad.g.vcf'))] for s in order],[])+['-O',str(merged),'-OVI','false'];r=run(cmd,label+'-merge');assert r.returncode==0,r.stderr
 final=out/(label+'.broad.vcf');cmd=['java','-Xmx512m','-jar',str(a.jar.resolve()),'GenotypeGVCFs','-R',str(out/'ref.fa'),'-V',str(merged),'-O',str(final),'-OVI','false'];r=run(cmd,label+'-final');assert r.returncode==0,r.stderr
 oracles.append({'order':order,'merged_variant':[x for x in rows(merged) if x.split('\t')[4]!='<NON_REF>'],'final':rows(final)})
blockers=[]
for order in [('ALT1','ALT2'),('ALT2','ALT1')]:
 target=out/('-'.join(order)+'.rust-merge.absent.g.vcf')
 cmd=[str(a.binary.resolve().parent/'examples/native_distinct_merge_dev'),str(out/'ref.fa')]+[str(out/(sample+'.rust.g.vcf')) for sample in order]+[str(target)]
 r=run(cmd,'-'.join(order)+'-rust-merge',True)
 assert r.returncode!=0 and not target.exists()
 assert 'unexpected or conflicting producer declaration' in r.stderr
 blockers.append({'order':order,'returncode':r.returncode,'error':r.stderr.strip()})
report={'seed':87405,'position':pos,'REF':seq[pos-1],'ALT':alts,'ploidy':2,'callers':callers,'Broad_only_downstream':oracles,'Rust_merge_final_verified':False,'merge_blockers':blockers,'negative':['no clobber both','read boundary both'],'input_hashes':{p.name:sha(p) for p in out.iterdir() if p.suffix in ['.fa','.fai','.dict','.bam','.bai']},'oracle_hashes':{p.name:sha(p) for p in out.glob('*.broad*vcf')}}
(out/'results.json').write_text(json.dumps(report,indent=2)+'\n');(out/'commands.json').write_text(json.dumps(commands,indent=2)+'\n');print(json.dumps(report))
