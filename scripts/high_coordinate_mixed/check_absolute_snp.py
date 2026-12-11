"""Hash-locked artificial high-coordinate Caller validation, no Broad-derived generation."""
import argparse,hashlib,json,os,subprocess
from pathlib import Path
import pysam
p=argparse.ArgumentParser(description=__doc__)
for n in ('baseline','binary','output','small-reference'):p.add_argument('--'+n,type=Path,required=True)
a=p.parse_args();base=a.baseline.resolve();out=a.output.resolve();exe=a.binary.resolve()
sha=lambda f:hashlib.file_digest(f.open('rb'),'sha256').hexdigest()
for n,h in json.loads((base/'input-sha256.json').read_text()).items():assert sha(base/n)==h,n
out.mkdir(exist_ok=False);commands=[]
def run(ref,bam,region,dest,label):
 cmd=[str(exe),str(ref),str(bam),region,str(dest)];commands.append(cmd)
 r=subprocess.run(cmd,capture_output=True,text=True,env=os.environ|{'PATH':''})
 (out/(label+'.log')).write_text(r.stdout+r.stderr);return r
region='artificialHigh:536871812-536872312';target=out/'rust.g.vcf'
r=run(base/'ref.fa',base/'A.bam',region,target,'positive');assert r.returncode==0,r.stderr
rows=lambda f:[l for l in f.read_text().splitlines() if not l.startswith('#')]
actual=rows(target);expected=rows(base/'broad.g.vcf')
assert actual==expected,[(i,x,y) for i,(x,y) in enumerate(zip(actual,expected)) if x!=y][:1]
with pysam.VariantFile(str(target)) as f:assert len(list(f))==22
saved=target.read_bytes();r=run(base/'ref.fa',base/'A.bam',region,target,'existing');assert r.returncode!=0 and target.read_bytes()==saved
negative={}
for label,ref,reg in [('outside-reads',base/'ref.fa','artificialHigh:536871000-536871500'),('wrong-reference',a.small_reference.resolve(),region)]:
 dest=out/(label+'.g.vcf');r=run(ref,base/'A.bam',reg,dest,label);assert r.returncode!=0 and not dest.exists();negative[label]=r.stderr.strip()
# A separate sidecar directory aliases the immutable bytes, never edits the source.
bad=out/'bad-dictionary';bad.mkdir();os.link(base/'ref.fa',bad/'ref.fa');os.link(base/'ref.fa.fai',bad/'ref.fa.fai')
text=(base/'ref.dict').read_text();old=text.split('M5:')[1].strip();(bad/'ref.dict').write_text(text.replace(old,'0'*32))
dest=out/'bad-dictionary.g.vcf';r=run(bad/'ref.fa',base/'A.bam',region,dest,'bad-dictionary');assert r.returncode!=0 and not dest.exists();negative['bad-dictionary']=r.stderr.strip()
result={'absolute_position':536872081,'complete_data_rows_equal':len(actual),'HTSlib_rows':22,'existing_unchanged':True,'negatives':negative,'default_CLI_changed':False,'three_stage_verified':False,'output_sha256':sha(target)}
(out/'results.json').write_text(json.dumps(result,indent=2)+'\n');(out/'commands.json').write_text(json.dumps(commands,indent=2)+'\n');print(json.dumps(result))
