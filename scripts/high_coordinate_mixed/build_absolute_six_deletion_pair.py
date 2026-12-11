"""Independent artificial covered-reference six-ploid BAM and real Broad pair oracle."""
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
 header={'HD':{'VN':'1.6','SO':'coordinate'},'SQ':[{'SN':contig,'LN':ref.get_reference_length(contig)}],'RG':[{'ID':'SIXREF','SM':'SIXREF','PL':'ILLUMINA','LB':'artificial'}]}
 with pysam.AlignmentFile(str(o/'SIXREF.bam'),'wb',header=header) as dst:
  for i in range(30):
   pos=(1<<29)+1099+i//2;r=pysam.AlignedSegment(dst.header);r.query_name='artificial_reference_'+str(i);r.reference_id=0;r.reference_start=pos;r.flag=16 if i%2 else 0;r.mapping_quality=60;r.cigartuples=[(0,110)];r.query_sequence=ref.fetch(contig,pos,pos+110);r.query_qualities=[40]*110;r.set_tag('RG','SIXREF');dst.write(r)
pysam.index('-c',str(o/'SIXREF.bam'))
def run(c,label,empty=False):
 commands.append(c);r=subprocess.run(c,env=os.environ|({'PATH':''} if empty else {}),capture_output=True,text=True);(o/(label+'.log')).write_text(r.stdout+r.stderr);(o/'commands.json').write_text(json.dumps(commands,indent=2)+'\n');assert r.returncode==0,r.stderr
base=['java','-Xmx512m','-jar',str(a.jar.resolve())]
for sample,bam,exe in [('SIXDEL',d/'SIXDEL.bam','check_absolute_six_deletion_gvcf_dev'),('SIXREF',o/'SIXREF.bam','check_absolute_six_reference_dev')]:
 run(base+['HaplotypeCaller','-R',str(w/'ref.fa'),'-I',str(bam),'-L',region,'--sample-ploidy','6','-ERC','GVCF','-OVI','false','-O',str(o/(sample+'.broad.g.vcf'))],sample+'-Broad')
 run([str(bins/exe),str(w/'ref.fa'),str(bam),region,str(o/(sample+'.rust.g.vcf'))],sample+'-Rust',True)
 rows=lambda p:[s for s in p.read_text().splitlines() if not s.startswith('#')]
 assert rows(o/(sample+'.broad.g.vcf'))==rows(o/(sample+'.rust.g.vcf')),sample
for order in [('SIXDEL','SIXREF'),('SIXREF','SIXDEL')]:
 label='-'.join(order)
 run(base+['CombineGVCFs','-R',str(w/'ref.fa'),'-V',str(o/(order[0]+'.broad.g.vcf')),'-V',str(o/(order[1]+'.broad.g.vcf')),'-OVI','false','-O',str(o/(label+'.broad.g.vcf'))],label)
report={'Caller_rows':{s:len(rows(o/(s+'.rust.g.vcf'))) for s in ['SIXDEL','SIXREF']},'Broad_merge_rows':{label:len(rows(o/(label+'.broad.g.vcf'))) for label in ['SIXDEL-SIXREF','SIXREF-SIXDEL']},'reference_sha256':sha(w/'ref.fa'),'original_deletion_BAM_sha256':sha(d/'SIXDEL.bam'),'hashes':{f.name:sha(f) for f in o.iterdir() if f.suffix in ('.bam','.csi','.vcf')}}
(o/'results.json').write_text(json.dumps(report,indent=2)+'\n');print(json.dumps(report))
