"""Artificial SNP at the second deleted base; independent Broad before Rust."""
import argparse,hashlib,json,os,subprocess,time
from pathlib import Path
import pysam
p=argparse.ArgumentParser(description=__doc__)
for n in ('fixture','deletion','caller','jar','bin-dir','output'):p.add_argument('--'+n,type=Path,required=True)
a=p.parse_args();o=a.output.resolve();o.mkdir(exist_ok=False);f=a.fixture.resolve();d=a.deletion.resolve();caller=a.caller.resolve();bins=a.bin_dir.resolve();ref=f/'ref.fa'
def sha(p):
 with p.open('rb') as h:return hashlib.file_digest(h,'sha256').hexdigest()
r=json.loads((d/'results.json').read_text());cr=json.loads((caller/'results.json').read_text());assert sha(ref)==r['reference_sha256'];assert sha(caller/'DELETE2.rust.g.vcf')==cr['sha256']
for n in ['DELETE2.bam','DELETE2.bam.csi']:assert sha(d/n)==r['hashes'][n]
assert sha(a.jar)=='882e180707e0e6887885853fc486fa54098620fe9a80bdcdaaa655c7e3861365'
contig=r['contig'];anchor=r['anchor'];snp=anchor+2;region=r['region'];commands={};stages={};report={}
with pysam.FastaFile(str(ref)) as h,pysam.AlignmentFile(str(d/'DELETE2.bam'),'rb') as original:
 header={'HD':{'VN':'1.6','SO':'coordinate'},'SQ':[{'SN':contig,'LN':h.get_reference_length(contig)}],'RG':[{'ID':'SPAN2','SM':'SPAN2','PL':'ILLUMINA'}]}
 base=h.fetch(contig,snp-1,snp);alt=next(b for b in 'ACGT' if b!=base)
 with pysam.AlignmentFile(str(o/'SPAN2.bam'),'wb',header=header) as dst:
  for j,old in enumerate(original):
   pos=old.reference_start;seq=list(h.fetch(contig,pos,pos+110));offset=snp-1-pos;assert seq[offset]==base
   if j%2==0:seq[offset]=alt
   read=pysam.AlignedSegment(dst.header);read.query_name='artificial_second_span_'+str(j);read.reference_id=0;read.reference_start=pos;read.flag=old.flag;read.mapping_quality=60;read.cigartuples=[(0,110)];read.query_sequence=''.join(seq);read.query_qualities=[40]*110;read.set_tag('RG','SPAN2');dst.write(read)
pysam.index('-c',str(o/'SPAN2.bam'))
def save():
 report.update({'commands':commands,'stages':stages});(o/'progress.json').write_text(json.dumps(report,indent=2)+'\n')
def run(label,c,rust=False):
 commands[label]=c;t=time.monotonic();q=subprocess.run(c,capture_output=True,text=True,env=os.environ|({'PATH':''} if rust else {}));stages[label]={'returncode':q.returncode,'seconds':time.monotonic()-t};(o/(label+'.log')).write_text(q.stdout+q.stderr);save();return q
rows=lambda p:[x for x in p.read_text().splitlines() if not x.startswith('#')]
java=['java','-Xmx512m','-jar',str(a.jar.resolve())]
for sample,bam in [('DELETE2',d/'DELETE2.bam'),('SPAN2',o/'SPAN2.bam')]:
 q=run(sample+'-Broad-Caller',java+['HaplotypeCaller','-R',str(ref),'-I',str(bam),'-L',region,'--sample-ploidy','6','-ERC','GVCF','-OVI','false','-O',str(o/(sample+'.broad.g.vcf'))]);assert q.returncode==0,q.stderr
v=[x.split('\t') for x in rows(o/'SPAN2.broad.g.vcf') if x.split('\t')[4]!='<NON_REF>'];assert len(v)==1 and int(v[0][1])==snp and v[0][3]==base and v[0][4]==alt+',<NON_REF>'
assert rows(o/'DELETE2.broad.g.vcf')==rows(caller/'DELETE2.rust.g.vcf')
report['Broad_confirmed_second_base_SNP']=True;save()
for order in [('DELETE2','SPAN2'),('SPAN2','DELETE2')]:
 label='-'.join(order);merged=o/(label+'.broad.g.vcf');final=o/(label+'.broad.vcf')
 q=run(label+'-Broad-merge',java+['CombineGVCFs','-R',str(ref)]+sum([['-V',str(o/(s+'.broad.g.vcf'))] for s in order],[])+['-OVI','false','-O',str(merged)]);assert q.returncode==0,q.stderr
 q=run(label+'-Broad-final',java+['GenotypeGVCFs','-R',str(ref),'-V',str(merged),'-OVI','false','-O',str(final)]);assert q.returncode==0,q.stderr
q=run('SPAN2-Rust-Caller',[str(bins/'check_absolute_hexaploid_dev'),str(ref),str(o/'SPAN2.bam'),region,str(o/'SPAN2.rust.g.vcf')],True)
assert q.returncode==0,q.stderr
assert rows(o/'SPAN2.rust.g.vcf')==rows(o/'SPAN2.broad.g.vcf')
start,end=region.split(':')[1].split('-');products={'DELETE2':['deletion',str(d/'DELETE2.bam'),str(caller/'DELETE2.rust.g.vcf')],'SPAN2':['snp',str(o/'SPAN2.bam'),str(o/'SPAN2.rust.g.vcf')]}
report.update({'contig':contig,'anchor':anchor,'snp':snp,'region':region,'Caller_rows':{s:len(rows(o/(s+'.broad.g.vcf'))) for s in products},'Caller_equal':True,'before':{}})
for order in [('DELETE2','SPAN2'),('SPAN2','DELETE2')]:
 label='-'.join(order);target=o/(label+'.before.g.vcf');c=[str(bins/'check_absolute_six_overlap_merge_dev'),str(ref),contig,start,end]+sum([products[s] for s in order],[])+[str(target)];q=run(label+'-Rust-before',c,True);report['before'][label]={'returncode':q.returncode,'error':q.stderr.strip(),'output_exists':target.exists()};save()
report.pop('commands');report['reference_sha256']=sha(ref);report['deletion_bam_sha256']=sha(d/'DELETE2.bam');report['deletion_Caller_sha256']=sha(caller/'DELETE2.rust.g.vcf');report['hashes']={x.name:sha(x) for x in o.iterdir() if x.suffix in ('.bam','.csi','.vcf')};(o/'commands.json').write_text(json.dumps(commands,indent=2)+'\n');(o/'results.json').write_text(json.dumps(report,indent=2)+'\n');print(json.dumps({k:v for k,v in report.items() if k!='hashes'}))
