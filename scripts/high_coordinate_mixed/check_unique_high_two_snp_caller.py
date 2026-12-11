"""Compare one continuous Rust Caller request to independently frozen Broad two-SNP oracle."""
import argparse,concurrent.futures,hashlib,json,os,subprocess
from pathlib import Path
import pysam
p=argparse.ArgumentParser()
for n in ('baseline','oracle','bin-dir','output'):p.add_argument('--'+n,type=Path,required=True)
a=p.parse_args();base=a.baseline.resolve();oracle=a.oracle.resolve();bins=a.bin_dir.resolve();out=a.output.resolve()
def sha(p):
 with p.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
for root,m in [(base,'input-sha256.json'),(oracle,'sha256.json')]:
 for n,h in json.loads((root/m).read_text()).items():assert sha(root/n)==h
assert json.loads((oracle/'oracle-gate.json').read_text())['two_SNP_gate']
out.mkdir(exist_ok=False);commands=[];region='artificialHigh:536871312-536872312'
rows=lambda p:[l for l in p.read_text().splitlines() if not l.startswith('#')]
def run(tool,bam,target,label):
 cmd=[str(bins/tool),str(base/'ref.fa'),str(bam),region,str(target)];commands.append(cmd);r=subprocess.run(cmd,capture_output=True,text=True,env=os.environ|{'PATH':''});(out/(label+'.log')).write_text(r.stdout+r.stderr);(out/'commands.json').write_text(json.dumps(commands,indent=2)+'\n');return r
# Old one-SNP guard remains active; the new example does not replace it.
def old():
 t=out/'old.must-not-exist';r=run('check_absolute_hexaploid_dev',oracle/'TWO.bam',t,'old-guard');assert r.returncode!=0 and not t.exists();return r.stderr.strip()
def call(sample):
 tool='check_absolute_hexaploid_two_dev' if sample=='TWO' else 'check_absolute_six_reference_dev';t=out/(sample+'.g.vcf');r=run(tool,oracle/(sample+'.bam'),t,sample)
 if r.returncode!=0:return {'sample':sample,'error':r.stderr.strip(),'output_exists':t.exists()}
 assert r.stderr.strip()=='full reference audits: 1'
 x,y=rows(t),rows(oracle/(sample+'-full.g.vcf'))
 if x!=y:
  return {'sample':sample,'first_difference':next(((i,r,b) for i,(r,b) in enumerate(zip(x,y)) if r!=b),['length',len(x),len(y)])}
 with pysam.VariantFile(str(t)) as f:records=list(f);assert all(len(r.samples[sample]['GT'])==6 for r in records)
 variants=[l for l in x if l.split('\t')[4]!='<NON_REF>']
 if sample=='TWO':
  assert len(variants)==2
  for i,v in enumerate(variants):
   independent=[l for j in range(2) for l in rows(oracle/(sample+f'-site{j}.g.vcf')) if l.split('\t')[1]==v.split('\t')[1] and l.split('\t')[4]!='<NON_REF>'];assert independent==[v]
 gz=Path(str(t)+'.gz');pysam.tabix_compress(str(t),str(gz));pysam.tabix_index(str(gz),preset='vcf',csi=True)
 queries=[]
 with pysam.VariantFile(str(gz)) as f:
  for pos in [536871311,536871312,536871611,536871612,536871613,536871900,536872080,536872081,536872082,536872312,536872313]:
   got=[str(r).strip() for r in f.fetch('artificialHigh',pos-1,pos)];expected=[str(r).strip() for r in records if r.start<pos and r.stop>=pos];assert got==expected;queries.append([pos,len(got)])
 h=sha(t);r=run(tool,oracle/(sample+'.bam'),t,sample+'-existing');assert r.returncode!=0 and sha(t)==h
 return {'sample':sample,'rows_exact':len(x),'variants':len(variants),'reference_audits':1,'queries':queries}
with concurrent.futures.ThreadPoolExecutor(max_workers=2) as pool:
 f=pool.submit(old);results=list(pool.map(call,['TWO','REF']));guard=f.result()
report={'results':results,'old_guard':guard,'default_CLI_changed':False,'downstream_admitted':False,'CSI':'external HTSlib','oracle':'fresh full-window and independent single-site Broad calls from same BAM'}
(out/'results.json').write_text(json.dumps(report,indent=2)+'\n');print(json.dumps(report));assert all('rows_exact' in r for r in results),'Caller comparison did not pass'
