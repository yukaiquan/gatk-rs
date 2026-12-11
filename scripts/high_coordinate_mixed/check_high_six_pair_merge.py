"""Independent high-coordinate six-ploid SNP + six-ploid reference merge, no final calling."""
import argparse,concurrent.futures,hashlib,json,os,subprocess
from pathlib import Path
import pysam
p=argparse.ArgumentParser(description=__doc__)
for k in ('baseline','pair-oracle','six-caller','reference-product','jar','bin-dir','output'):p.add_argument('--'+k,type=Path,required=True)
a=p.parse_args();base=a.baseline.resolve();pair=a.pair_oracle.resolve();six=a.six_caller.resolve();bins=a.bin_dir.resolve();out=a.output.resolve()
def sha(p):
 with p.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
for root,manifest in [(base,'input-sha256.json'),(pair,'sha256.json'),(six,'sha256.json')]:
 for n,h in json.loads((root/manifest).read_text()).items():assert sha(root/n)==h,n
assert sha(a.jar)=='882e180707e0e6887885853fc486fa54098620fe9a80bdcdaaa655c7e3861365'
out.mkdir(exist_ok=False);commands=[];region='artificialHigh:536871812-536872312'
def run(cmd,label,rust=False):
 commands.append(cmd);r=subprocess.run(cmd,capture_output=True,text=True,env=os.environ|({'PATH':''} if rust else {}));(out/(label+'.log')).write_text(r.stdout+r.stderr);return r
broad=['java','-Xmx512m','-jar',str(a.jar.resolve())]
for n,bam,ploidy in [('A',base/'A.bam',6),('R',pair/'R.bam',6)]:
 q=run(broad+['HaplotypeCaller','-R',str(base/'ref.fa'),'-I',str(bam),'-L',region,'-ERC','GVCF','--sample-ploidy',str(ploidy),'-O',str(out/('Broad-'+n+'.g.vcf')),'-OVI','false'],'Broad-'+n);assert q.returncode==0,q.stderr
parts={'A':['snp',str(base/'A.bam'),str(six/'rust.g.vcf')],'R':['reference',str(pair/'R.bam'),str(a.reference_product.resolve())]}
def cmd(order,target,custom=None,tool='check_absolute_six_pair_merge_dev'):
 d=custom or parts;return [str(bins/tool),str(base/'ref.fa'),'artificialHigh','536871812','536872312']+sum([d[n] for n in order],[])+[str(target)]
rows=lambda p:[l for l in p.read_text().splitlines() if not l.startswith('#')]
assert rows(six/'rust.g.vcf')==rows(out/'Broad-A.g.vcf')
assert rows(a.reference_product)==rows(out/'Broad-R.g.vcf')
queries={}
for order in ['AR','RA']:
 q=run(broad+['CombineGVCFs','-R',str(base/'ref.fa')]+sum([['-V',str(out/('Broad-'+n+'.g.vcf'))] for n in order],[])+['-O',str(out/('Broad-'+order+'.g.vcf')),'-OVI','false'],'Broad-'+order);assert q.returncode==0,q.stderr
 target=out/(order+'.g.vcf');q=run(cmd(order,target),order,True);assert q.returncode==0,q.stderr
 assert q.stderr.strip()=='full reference audits: 1' and not q.stdout
 x,y=rows(target),rows(out/('Broad-'+order+'.g.vcf'))
 if x!=y:
  (out/'first-difference.json').write_text(json.dumps(next(((i,r,b) for i,(r,b) in enumerate(zip(x,y)) if r!=b),('length',len(x),len(y))),indent=2));raise AssertionError('merged row mismatch')
 with pysam.VariantFile(str(target)) as f:
  records=list(f);assert list(f.header.samples)==['A','R']
  for r in records:
   assert len(r.samples['A']['GT'])==6 and len(r.samples['R']['GT'])==6
   assert len(r.samples['A']['PL'])==(7 if r.alts==('<NON_REF>',) else 28)
   assert len(r.samples['R']['PL'])==(7 if r.alts==('<NON_REF>',) else 28)
 gz=Path(str(target)+'.gz');pysam.tabix_compress(str(target),str(gz));pysam.tabix_index(str(gz),preset='vcf',csi=True)
 queries[order]=[]
 with pysam.VariantFile(str(gz)) as f:
  for pos in [536871811,536871812,536872080,536872081,536872082,536872312,536872313]:
   got=[str(r).strip() for r in f.fetch('artificialHigh',pos-1,pos)];expected=[str(r).strip() for r in records if r.start<pos and r.stop>=pos];assert got==expected;queries[order].append([pos,len(got)])
 h=sha(target);q=run(cmd(order,target),'existing-'+order,True);assert q.returncode!=0 and sha(target)==h
bad=out/'bad.g.vcf';s=(six/'rust.g.vcf').read_text();bad.write_text(s.replace('END=536872312','END=536872313'));assert bad.read_text()!=s
spoof=out/'spoof.g.vcf';spoof.write_text(s.replace('gatk-rust-absolute-hexaploid-snp-development-v1','gatk-rust-absolute-snp-development-v1'))
bam=out/'bad.bam';bam.write_bytes((base/'A.bam').read_bytes());Path(str(bam)+'.csi').write_bytes((base/'A.bam.csi').read_bytes()[:12])
cases=[('late-END',{'A':['snp',str(base/'A.bam'),str(bad)],'R':parts['R']}),('source',{'A':['snp',str(base/'A.bam'),str(spoof)],'R':parts['R']}),('CSI',{'A':['snp',str(bam),str(six/'rust.g.vcf')],'R':parts['R']})]
def negative(case):
 name,d=case;target=out/(name+'.must-not-exist');q=run(cmd('AR',target,d),name,True);assert q.returncode!=0 and not target.exists();return name,q.stderr.strip()
with concurrent.futures.ThreadPoolExecutor(max_workers=2) as pool:negatives=dict(pool.map(negative,cases))
# Old diploid entry must not silently accept the new product.
target=out/'old-entry.must-not-exist';q=run(cmd('AR',target,tool='check_absolute_pair_merge_dev'),'old-entry',True);assert q.returncode!=0 and not target.exists()
result={'Caller_rows_exact':{'A':len(rows(six/'rust.g.vcf')),'R':len(rows(a.reference_product))},'merged_rows_exact':{order:len(rows(out/(order+'.g.vcf'))) for order in ['AR','RA']},'sample_ploidies':[6,6],'variant_PL_widths':[28,28],'reference_PL_widths':[7,7],'full_reference_audits_per_merge':1,'external_HTSlib_CSI_queries':queries,'HTSlib':pysam.__samtools_version__,'negatives':negatives,'old_diploid_entry_rejects':True,'default_CLI_changed':False,'final_genotyping_tested':False}
(out/'results.json').write_text(json.dumps(result,indent=2)+'\n');(out/'commands.json').write_text(json.dumps(commands,indent=2)+'\n');(out/'sha256.json').write_text(json.dumps({p.name:sha(p) for p in out.glob('*.g.vcf')},indent=2)+'\n');print(json.dumps(result))
