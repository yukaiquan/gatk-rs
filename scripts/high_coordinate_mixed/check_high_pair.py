"""Restricted absolute Caller -> independently replayed merge. No final genotyping."""
import argparse,concurrent.futures,hashlib,json,os,shutil,subprocess
from pathlib import Path
import pysam
p=argparse.ArgumentParser()
for k in ('baseline','oracle','bin-dir','output'):p.add_argument('--'+k,type=Path,required=True)
p.add_argument('--reuse',action='store_true');a=p.parse_args();base=a.baseline.resolve();oracle=a.oracle.resolve();bins=a.bin_dir.resolve();out=a.output.resolve()
sha=lambda p:hashlib.file_digest(p.open('rb'),'sha256').hexdigest()
for root,manifest in [(base,'input-sha256.json'),(oracle,'sha256.json')]:
 for n,h in json.loads((root/manifest).read_text()).items():assert sha(root/n)==h,n
if not a.reuse:out.mkdir(exist_ok=False)
commands=[];region='artificialHigh:536871812-536872312'
def run(cmd,label):
 commands.append(cmd);r=subprocess.run(cmd,capture_output=True,text=True,env=os.environ|{'PATH':''});(out/(label+'.log')).write_text(r.stdout+r.stderr);return r
for n,bam,tool in [('A',base/'A.bam','check_absolute_snp_dev'),('R',oracle/'R.bam','check_absolute_reference_dev')]:
 cmd=[str(bins/tool),str(base/'ref.fa'),str(bam),region,str(out/(n+'.g.vcf'))]
 if a.reuse:assert (out/(n+'.g.vcf')).is_file();commands.append(cmd)
 else:r=run(cmd,n);assert r.returncode==0,r.stderr
args={'A':['snp',str(base/'A.bam'),str(out/'A.g.vcf')],'R':['reference',str(oracle/'R.bam'),str(out/'R.g.vcf')]}
def merge_args(order,target,parts=None):
 parts=parts or args
 return [str(bins/'check_absolute_pair_merge_dev'),str(base/'ref.fa'),'artificialHigh','536871812','536872312']+sum([parts[n] for n in order],[])+[str(target)]
for order in ['AR','RA']:
 cmd=merge_args(order,out/(order+'.g.vcf'))
 if a.reuse:assert (out/(order+'.g.vcf')).is_file();commands.append(cmd)
 else:r=run(cmd,order);assert r.returncode==0,r.stderr
rows=lambda f:[l for l in f.read_text().splitlines() if not l.startswith('#')]
counts={};queries={}
for n in ['A','R','AR','RA']:
 target=out/(n+'.g.vcf');assert rows(target)==rows(oracle/(n+'.g.vcf')),n
 with pysam.VariantFile(str(target)) as f:counts[n]=len(list(f))
 # External format interoperability, not a Rust BGZF/CSI publisher claim.
 gz=out/(n+'.g.vcf.gz');pysam.tabix_compress(str(target),str(gz),force=False);pysam.tabix_index(str(gz),preset='vcf',csi=True)
 queries[n]=[]
 with pysam.VariantFile(str(gz)) as f:
  for pos in [536871811,536871812,536872080,536872081,536872082,536872312,536872313]:
   got=[str(r).strip() for r in f.fetch('artificialHigh',pos-1,pos)]
   with pysam.VariantFile(str(target)) as scan:expected=[str(r).strip() for r in scan if r.start<pos and r.stop>=pos]
   assert got==expected,(n,pos);queries[n].append([pos,len(got)])
for order in ['AR','RA']:
 target=out/(order+'.g.vcf');h=sha(target);r=run(merge_args(order,target),'existing-'+order);assert r.returncode!=0 and sha(target)==h
bad=out/'late-END.g.vcf';text=(out/'R.g.vcf').read_text();lines=text.splitlines();lines[-1]=lines[-1].replace('END=536872312','END=536872313');assert lines[-1]!=text.splitlines()[-1];bad.write_text('\n'.join(lines)+'\n')
copy=out/'bad-index.bam';shutil.copyfile(base/'A.bam',copy);Path(str(copy)+'.csi').write_bytes((base/'A.bam.csi').read_bytes()[:12])
cases=[]
for label,part in [('late-END',{'A':args['A'],'R':['reference',str(oracle/'R.bam'),str(bad)]}),('wrong-BAM',{'A':args['A'],'R':['reference',str(base/'A.bam'),str(out/'R.g.vcf')]}),('bad-CSI',{'A':['snp',str(copy),str(out/'A.g.vcf')],'R':args['R']})]:cases.append((label,part))
def negative(case):
 label,part=case;dest=out/(label+'-result.g.vcf');r=run(merge_args('AR',dest,part),label);assert r.returncode!=0 and not dest.exists();return label,r.stderr.strip()
with concurrent.futures.ThreadPoolExecutor(max_workers=2) as pool:negatives=dict(pool.map(negative,cases))
result={'full_data_rows_exact':counts,'orders':['AR','RA'],'HTSlib':pysam.__samtools_version__,'external_HTSlib_CSI_queries':queries,'negatives':negatives,'existing_unchanged':True,'default_CLI_changed':False,'final_genotyping_tested':False}
(out/'results.json').write_text(json.dumps(result,indent=2)+'\n');(out/'commands.json').write_text(json.dumps(commands,indent=2)+'\n');print(json.dumps(result))
