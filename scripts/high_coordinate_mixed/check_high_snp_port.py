"""New artificial absolute-coordinate SNP: Broad run, Rust gates, no coordinate rewrite of outputs."""
import argparse,hashlib,json,os,shutil,subprocess
from pathlib import Path
import pysam
p=argparse.ArgumentParser(description=__doc__)
for k in ('fixture','jar','bin-dir','binary','output'):p.add_argument('--'+k,type=Path,required=True)
p.add_argument('--resume',action='store_true')
a=p.parse_args();o=a.output.resolve();bins=a.bin_dir.resolve();w=a.fixture.resolve()
sha=lambda p:hashlib.file_digest(p.open('rb'),'sha256').hexdigest()
for n,h in json.loads(Path(__file__).with_name('hexaploid-caller-sha256.json').read_text())['inputs'].items():assert sha(w/n)==h,n
assert sha(a.jar)=='882e180707e0e6887885853fc486fa54098620fe9a80bdcdaaa655c7e3861365'
assert shutil.disk_usage(o.parent).free>2_000_000_000
shift=1<<29;length=shift+2000;start=shift+900;end=shift+1400;snp=shift+1169
with pysam.FastaFile(str(w/'ref.fa')) as f:local=f.fetch('artificialHigh').encode()
assert len(local)==2000
commands=[]
def run(cmd,label,empty=False):
 commands.append(cmd);r=subprocess.run(cmd,capture_output=True,text=True,env=os.environ|({'PATH':''} if empty else {}));(o/(label+'.log')).write_text(r.stdout+r.stderr);return r
if not a.resume:
 o.mkdir(exist_ok=False);md5=hashlib.md5();width=80
 with (o/'ref.fa').open('wb') as f:
  f.write(b'>artificialHigh\n')
  block=(b'ACGT'*20+b'\n')*32768
  full=shift//width
  for i in range(0,full,32768):
   n=min(32768,full-i);f.write(block[:n*81]);md5.update((b'ACGT'*20)*n)
  tail=b'ACGT'*(shift%width//4)+local
  for i in range(0,len(tail),80):chunk=tail[i:i+80];f.write(chunk+b'\n');md5.update(chunk)
 pysam.faidx(str(o/'ref.fa'))
 (o/'ref.dict').write_text(f'@HD\tVN:1.6\tSO:unsorted\n@SQ\tSN:artificialHigh\tLN:{length}\tM5:{md5.hexdigest()}\n')
 with pysam.AlignmentFile(str(w/'A.bam'),'rb') as src:
  header=src.header.to_dict();header['SQ'][0]['LN']=length
  with pysam.AlignmentFile(str(o/'A.bam'),'wb',header=header) as out:
   for r in src:r.reference_start+=shift;out.write(r)
 pysam.index('-c',str(o/'A.bam'))
 cmd=['java','-Xmx512m','-jar',str(a.jar.resolve()),'HaplotypeCaller','-R',str(o/'ref.fa'),'-I',str(o/'A.bam'),'-L',f'artificialHigh:{start}-{end}','-ERC','GVCF','-O',str(o/'broad.g.vcf'),'-OVI','false']
 r=run(cmd,'Broad');assert r.returncode==0,r.stderr
 (o/'input-sha256.json').write_text(json.dumps({n:sha(o/n) for n in ['ref.fa','ref.fa.fai','ref.dict','A.bam','A.bam.csi','broad.g.vcf']},indent=2)+'\n')
else:
 for n,h in json.loads((o/'input-sha256.json').read_text()).items():assert sha(o/n)==h,n
 md5value=(o/'ref.dict').read_text().split('M5:')[1].strip()
with pysam.VariantFile(str(o/'broad.g.vcf')) as f:
 rows=list(f);v=[r for r in rows if r.alts!=('<NON_REF>',)];assert len(v)==1 and v[0].pos==snp
 variant=str(v[0]).strip()
queries=[]
for lo,hi in [(start,start),(shift+1100,shift+1100),(shift+1101,shift+1101),(snp,snp),(shift+1219,shift+1219),(shift+1220,shift+1220),(end,end)]:
 with pysam.AlignmentFile(str(o/'A.bam'),'rb') as f:names=sorted(r.query_name for r in f.fetch('artificialHigh',lo-1,hi));count=len(names)
 cmd=[str(bins/'check_bam_csi_records_dev'),str(o/'A.bam'),'artificialHigh',str(lo),str(hi)];r=run(cmd,f'CSI-{lo}',True);assert r.returncode==0,r.stderr;assert r.stdout.splitlines()==names
 queries.append([lo,hi,count])
negative=[]
for label in ['missing','truncated']:
 bam=o/('negative-'+label+'.bam');shutil.copyfile(o/'A.bam',bam)
 if label=='truncated':Path(str(bam)+'.csi').write_bytes((o/'A.bam.csi').read_bytes()[:12])
 r=run([str(bins/'check_bam_csi_records_dev'),str(bam),'artificialHigh',str(snp),str(snp)],'negative-'+label,True)
 assert r.returncode!=0 and not r.stdout;negative.append(label)
r=run([str(bins/'check_bam_csi_records_dev'),str(o/'A.bam'),'artificialHigh',str(length),str(length+1)],'negative-end',True)
assert r.returncode!=0 and not r.stdout;negative.append('end beyond contig')
r=run([str(bins/'check_record_window_dev'),str(o/'ref.fa'),'artificialHigh',str(start),str(end),str(o/'broad.g.vcf')],'reference-gate',True);assert r.returncode==0,r.stderr
target=o/'rust.g.vcf';r=run([str(a.binary.resolve()),'HaplotypeCaller','--rust-experimental','true','-R',str(o/'ref.fa'),'-I',str(o/'A.bam'),'-L',f'artificialHigh:{start}-{end}','-ERC','GVCF','-O',str(target),'--create-output-variant-index','false'],'public-rejection',True);assert r.returncode!=0 and not target.exists()
public_error=r.stderr.strip()
r=run([str(bins/'check_rust_caller_product_dev'),str(o/'ref.fa'),str(o/'A.bam'),f'artificialHigh:{start}-{end}',str(target),'2'],'replay-rejection',True);assert r.returncode!=0 and not target.exists();replay_error=r.stderr.strip()
r=run([str(bins/'check_deletion_likelihood_dev'),str(o/'ref.fa'),str(o/'A.bam'),f'artificialHigh:{start}-{end}'],'core-rejection',True);assert r.returncode!=0 and not r.stdout;core_error=r.stderr.strip()
result={'shift_for_constructing_new_inputs':shift,'absolute_SNP':snp,'reference_bytes':(o/'ref.fa').stat().st_size,'reference_M5':(md5value if a.resume else md5.hexdigest()),'Broad_actual_rows':len(rows),'Broad_variant':variant,'BAM_CSI_queries':queries,'reference_gate':(o/'reference-gate.log').read_text().strip(),'public_error':public_error,'replay_error':replay_error,'core_error':core_error,'index_negatives':negative,'Rust_called_rows':0,'high_coordinate_end_to_end':False,'default_changed':False}
(o/'results.json').write_text(json.dumps(result,indent=2)+'\n');(o/'commands.json').write_text(json.dumps(commands,indent=2)+'\n');(o/'sha256.json').write_text(json.dumps({n:sha(o/n) for n in ['ref.fa','ref.fa.fai','ref.dict','A.bam','A.bam.csi','broad.g.vcf']},indent=2)+'\n');print(json.dumps(result))
