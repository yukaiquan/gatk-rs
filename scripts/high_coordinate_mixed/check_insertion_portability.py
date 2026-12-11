"""New seeded artificial insertion migration; Broad is comparison-only."""
import argparse, concurrent.futures, hashlib, json, os, random, shutil, subprocess, time
from pathlib import Path
import pysam
p=argparse.ArgumentParser(description=__doc__)
for n in ('jar','bin-dir','output'):p.add_argument('--'+n,type=Path,required=True)
p.add_argument('--reference-seed',type=int,default=912731)
p.add_argument('--read-seed',type=int,default=481903)
p.add_argument('--contig',default='syntheticMigration')
p.add_argument('--anchor',type=int,default=(1<<29)+1733)
a=p.parse_args();started=time.monotonic();o=a.output.resolve();b=a.bin_dir.resolve()
def sha(path):
 with path.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
assert sha(a.jar)=='882e180707e0e6887885853fc486fa54098620fe9a80bdcdaaa655c7e3861365'
assert a.contig.isalnum() and (1<<29)+600<a.anchor<(1<<29)+3400
assert shutil.disk_usage(o.parent).free>1_500_000_000
o.mkdir(exist_ok=False);commands={};report={'reference_seed':a.reference_seed,'read_seed':a.read_seed,'contig':a.contig,'anchor':a.anchor,'stages':{},'public_CLI_changed':False}
def save():
 report['seconds']=time.monotonic()-started
 (o/'results.json').write_text(json.dumps(report,indent=2)+'\n');(o/'commands.json').write_text(json.dumps(commands,indent=2)+'\n')
def run(label,c,rust=False):
 commands[label]=c;t=time.monotonic();q=subprocess.run(c,capture_output=True,text=True,env=os.environ|({'PATH':''} if rust else {}));(o/(label+'.log')).write_text(q.stdout+q.stderr)
 report['stages'][label]={'returncode':q.returncode,'seconds':time.monotonic()-t,'stderr_tail':q.stderr[-2000:] if q.returncode else ''};save();return q
rows=lambda path:[s for s in path.read_text().splitlines() if not s.startswith('#')]
def fields(row):
 v=row.split('\t');v[7]=';'.join(sorted(v[7].split(';')));return v
try:
 shift=1<<29;rng=random.Random(a.reference_seed);local=''.join(rng.choice('ACGT') for _ in range(4000)).encode();assert len(set(local[i:i+15] for i in range(len(local)-14)))==len(local)-14
 md5=hashlib.md5();ref=o/'ref.fa'
 with ref.open('wb') as f:
  f.write(('>'+a.contig+'\n').encode());full=shift//80;block=(b'ACGT'*20+b'\n')*32768
  for i in range(0,full,32768):
   n=min(32768,full-i);f.write(block[:81*n]);md5.update((b'ACGT'*20)*n)
  tail=(b'ACGT'*20)[:shift%80]+local
  for i in range(0,len(tail),80):chunk=tail[i:i+80];f.write(chunk+b'\n');md5.update(chunk)
 pysam.faidx(str(ref));(o/'ref.dict').write_text(f'@HD\tVN:1.6\tSO:unsorted\n@SQ\tSN:{a.contig}\tLN:{shift+4000}\tM5:{md5.hexdigest()}\n')
 start,end=a.anchor-269,a.anchor+231;region=f'{a.contig}:{start}-{end}';rr=random.Random(a.read_seed);offsets=sorted(rr.sample(range(20),15))
 with pysam.FastaFile(str(ref)) as f:
  flanks=f.fetch(a.contig,a.anchor-1,a.anchor+1);inserted=next(x for x in 'ACGT' if x not in flanks)
  for sample,variant in [('MIGALT',True),('MIGREF',False)]:
   header={'HD':{'VN':'1.6','SO':'coordinate'},'SQ':[{'SN':a.contig,'LN':shift+4000}],'RG':[{'ID':sample,'SM':sample,'PL':'ILLUMINA','LB':'artificial'}]}
   with pysam.AlignmentFile(str(o/(sample+'.bam')),'wb',header=header) as dst:
    for j,offset in enumerate(offsets):
     pos=a.anchor-70+offset;seq=f.fetch(a.contig,pos,pos+110);split=a.anchor-pos
     for strand in (0,1):
      alt=variant and strand==0;r=pysam.AlignedSegment(dst.header);r.query_name=f'artificial_{sample}_{rr.getrandbits(48)}';r.reference_id=0;r.reference_start=pos;r.flag=16 if strand else 0;r.mapping_quality=60;r.cigartuples=[(0,split),(1,1),(0,110-split)] if alt else [(0,110)];r.query_sequence=seq[:split]+inserted+seq[split:] if alt else seq;r.query_qualities=[40]*len(r.query_sequence);r.set_tag('RG',sample);dst.write(r)
   pysam.index('-c',str(o/(sample+'.bam')))
 report['geometry']={'region':region,'inserted':inserted,'flanks':flanks,'start_offsets':offsets,'reads_per_sample':30,'alt_support':15,'local_15mers_unique':True}
 report['input_hashes']={x.name:sha(x) for x in o.iterdir() if x.suffix in ('.fa','.fai','.dict','.bam','.csi')};save()
 java=['java','-Xmx512m','-jar',str(a.jar.resolve())]
 for sample in ('MIGALT','MIGREF'):
  q=run(sample+'-Broad',java+['HaplotypeCaller','-R',str(ref),'-I',str(o/(sample+'.bam')),'-L',region,'--sample-ploidy','6','-ERC','GVCF','-OVI','false','-O',str(o/(sample+'.broad.g.vcf'))]);assert q.returncode==0
 variants=[r.split('\t') for r in rows(o/'MIGALT.broad.g.vcf') if r.split('\t')[4]!='<NON_REF>']
 assert len(variants)==1 and int(variants[0][1])==a.anchor and variants[0][4]==variants[0][3]+inserted+',<NON_REF>'
 assert not [r for r in rows(o/'MIGREF.broad.g.vcf') if r.split('\t')[4]!='<NON_REF>']
 report['Broad_shape_gate']=True;save()
 for sample,exe in [('MIGALT','check_absolute_six_insertion_gvcf_dev'),('MIGREF','check_absolute_six_reference_dev')]:
  target=o/(sample+'.rust.g.vcf');q=run(sample+'-Rust',[str(b/exe),str(ref),str(o/(sample+'.bam')),region,str(target)],True)
  if q.returncode:
   report['blocker']={'stage':sample+' Caller','type':'Rust rejection','output_exists':target.exists()};save();raise RuntimeError('Rust Caller rejected; preserve evidence')
  actual,expected=rows(target),rows(o/(sample+'.broad.g.vcf'))
  (o/(sample+'.comparison.json')).write_text(json.dumps({'Rust':actual,'Broad':expected},indent=2)+'\n')
  if actual!=expected:
   first=next((i for i,(x,y) in enumerate(zip(actual,expected)) if x!=y),min(len(actual),len(expected)))
   report['blocker']={'stage':sample+' Caller','type':'data difference','first_row':first,'Rust':actual[first:first+1],'Broad':expected[first:first+1]};save();raise RuntimeError('Caller mismatch; stop downstream')
  report[sample+'_Caller_rows_equal']=len(actual);save()
 for order in [('MIGALT','MIGREF'),('MIGREF','MIGALT')]:
  label='-'.join(order);broad=o/(label+'.broad.g.vcf')
  q=run(label+'-Broad-merge',java+['CombineGVCFs','-R',str(ref)]+sum([['-V',str(o/(s+'.broad.g.vcf'))] for s in order],[])+['-OVI','false','-O',str(broad)]);assert q.returncode==0
  q=run(label+'-Broad-final',java+['GenotypeGVCFs','-R',str(ref),'-V',str(broad),'-OVI','false','-O',str(o/(label+'.broad.vcf'))]);assert q.returncode==0
  products=sum([['insertion' if s=='MIGALT' else 'reference',str(o/(s+'.bam')),str(o/(s+'.rust.g.vcf'))] for s in order],[])
  merged=o/(label+'.rust.g.vcf');q=run(label+'-Rust-merge',[str(b/'check_absolute_six_insertion_merge_dev'),str(ref),a.contig,str(start),str(end)]+products+[str(merged)],True);assert q.returncode==0
  assert rows(merged)==rows(broad),'merge data mismatch'
  final=o/(label+'.rust.vcf');q=run(label+'-Rust-final',[str(b/'check_absolute_six_insertion_final_dev'),str(ref),a.contig,str(start),str(end)]+products+[str(merged),str(final)],True);assert q.returncode==0
  assert list(map(fields,rows(final)))==list(map(fields,rows(o/(label+'.broad.vcf')))),'final data mismatch'
  report[label]={'merge_rows':len(rows(merged)),'final_rows':len(rows(final)),'all_fields_equal':True};save()
 report['complete']=True;save()
except Exception as e:
 report['stopped']=str(e);save();raise
