"""Independent artificial SNP inside a deletion span; Broad oracle and Rust boundary."""
import argparse,hashlib,json,subprocess,os
from pathlib import Path
import pysam
p=argparse.ArgumentParser(description=__doc__)
for n in ('fixture','deletion','jar','bin-dir','output'):p.add_argument('--'+n,type=Path,required=True)
a=p.parse_args();w=a.fixture.resolve();d=a.deletion.resolve();o=a.output.resolve();bins=a.bin_dir.resolve()
def sha(p):
 with p.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
locked=json.loads((d/'results.json').read_text());assert sha(w/'ref.fa')==locked['reference_sha256']
for n,h in locked['artifacts_sha256'].items():assert sha(d/n)==h
assert sha(a.jar)=='882e180707e0e6887885853fc486fa54098620fe9a80bdcdaaa655c7e3861365'
o.mkdir(exist_ok=False);contig='artificialHigh';region='artificialHigh:536871812-536872312';commands=[]
with pysam.FastaFile(str(w/'ref.fa')) as ref:
 header={'HD':{'VN':'1.6','SO':'coordinate'},'SQ':[{'SN':contig,'LN':ref.get_reference_length(contig)}],'RG':[{'ID':'SPAN_SNP','SM':'SPAN_SNP','PL':'ILLUMINA','LB':'artificial'}]}
 with pysam.AlignmentFile(str(o/'SPAN_SNP.bam'),'wb',header=header) as dst:
  for i in range(30):
   pos=(1<<29)+1099+i//2;r=pysam.AlignedSegment(dst.header);r.query_name='artificial_span_snp_'+str(i);r.reference_id=0;r.reference_start=pos;r.flag=16 if i%2 else 0;r.mapping_quality=60;r.cigartuples=[(0,110)];seq=list(ref.fetch(contig,pos,pos+110));offset=536872082-1-pos;assert seq[offset]=='G';seq[offset]='C' if i%2==0 else 'G';r.query_sequence=''.join(seq);r.query_qualities=[40]*110;r.set_tag('RG','SPAN_SNP');dst.write(r)
pysam.index('-c',str(o/'SPAN_SNP.bam'))
def run(c,label,empty=False):
 commands.append(c);r=subprocess.run(c,env=os.environ|({'PATH':''} if empty else {}),capture_output=True,text=True);(o/(label+'.log')).write_text(r.stdout+r.stderr);(o/'commands.json').write_text(json.dumps(commands,indent=2)+'\n');
 if not empty:assert r.returncode==0,r.stderr
 return r
base=['java','-Xmx512m','-jar',str(a.jar.resolve())]
for sample,bam,exe in [('SIXDEL',d/'SIXDEL.bam','check_absolute_six_deletion_gvcf_dev'),('SPAN_SNP',o/'SPAN_SNP.bam','check_absolute_hexaploid_dev')]:
 run(base+['HaplotypeCaller','-R',str(w/'ref.fa'),'-I',str(bam),'-L',region,'--sample-ploidy','6','-ERC','GVCF','-OVI','false','-O',str(o/(sample+'.broad.g.vcf'))],sample+'-Broad')
 q=run([str(bins/exe),str(w/'ref.fa'),str(bam),region,str(o/(sample+'.rust.g.vcf'))],sample+'-Rust',True)
 rows=lambda p:[s for s in p.read_text().splitlines() if not s.startswith('#')]
 (o/(sample+'.caller-comparison.json')).write_text(json.dumps({'returncode':q.returncode,'Broad':rows(o/(sample+'.broad.g.vcf')),'Rust':rows(o/(sample+'.rust.g.vcf')) if q.returncode==0 else [],'error':q.stderr},indent=2)+'\n')
# Stop if the independent Caller did not emit the intended actual overlap.
variants=lambda p:[x.split('\t') for x in rows(p) if x.split('\t')[4]!='<NON_REF>']
dv=variants(o/'SIXDEL.broad.g.vcf');sv=variants(o/'SPAN_SNP.broad.g.vcf')
assert len(dv)==len(sv)==1 and len(dv[0][3])==2 and len(sv[0][3])==1
assert int(sv[0][1])==int(dv[0][1])+1
for order in [('SIXDEL','SPAN_SNP'),('SPAN_SNP','SIXDEL')]:
 label='-'.join(order)
 run(base+['CombineGVCFs','-R',str(w/'ref.fa'),'-V',str(o/(order[0]+'.broad.g.vcf')),'-V',str(o/(order[1]+'.broad.g.vcf')),'-OVI','false','-O',str(o/(label+'.broad.g.vcf'))],label)
for order in [('SIXDEL','SPAN_SNP'),('SPAN_SNP','SIXDEL')]:
 label='-'.join(order)
 run(base+['GenotypeGVCFs','-R',str(w/'ref.fa'),'-V',str(o/(label+'.broad.g.vcf')),'-OVI','false','-O',str(o/(label+'.final.vcf'))],label+'-final')
report={'Caller_rows':{s:len(rows(o/(s+'.broad.g.vcf'))) for s in ['SIXDEL','SPAN_SNP']},'Broad_merge_rows':{label:len(rows(o/(label+'.broad.g.vcf'))) for label in ['SIXDEL-SPAN_SNP','SPAN_SNP-SIXDEL']},'reference_sha256':sha(w/'ref.fa'),'original_deletion_BAM_sha256':sha(d/'SIXDEL.bam'),'hashes':{f.name:sha(f) for f in o.iterdir() if f.suffix in ('.bam','.csi','.vcf')}}
(o/'results.json').write_text(json.dumps(report,indent=2)+'\n');print(json.dumps(report))
