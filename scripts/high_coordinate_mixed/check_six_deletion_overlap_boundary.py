"""Freeze the first actual unsupported stage; no provenance rewriting or admission changes."""
import argparse,concurrent.futures,hashlib,json,os,subprocess
from pathlib import Path
p=argparse.ArgumentParser(description=__doc__)
for n in ('fixture','deletion','baseline','binary','output'):p.add_argument('--'+n,type=Path,required=True)
a=p.parse_args();b=a.baseline.resolve();o=a.output.resolve();o.mkdir(exist_ok=False)
def sha(p):
 with p.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
r=json.loads((b/'results.json').read_text());assert sha(a.fixture/'ref.fa')==r['reference_sha256']
for n,h in r['hashes'].items():assert sha(b/n)==h,n
rows=lambda p:[l for l in p.read_text().splitlines() if not l.startswith('#')]
callers={}
for n in ['SIXDEL','SPAN_SNP']:
 x=rows(b/(n+'.rust.g.vcf'));y=rows(b/(n+'.broad.g.vcf'));assert x==y
 callers[n]={'exact_rows':len(x),'variants':[l for l in x if l.split('\t')[4]!='<NON_REF>']}
summary={};commands=[]
def trial(order):
 label='-'.join(order);target=o/(label+'.absent');c=[str(a.binary.resolve()),str((a.fixture/'ref.fa').resolve()),'artificialHigh','536871812','536872312']
 for n in order:c += [('deletion' if n=='SIXDEL' else 'reference'),str((a.deletion/'SIXDEL.bam').resolve() if n=='SIXDEL' else b/'SPAN_SNP.bam'),str(b/(n+'.rust.g.vcf'))]
 c += [str(target)];q=subprocess.run(c,capture_output=True,text=True,env=os.environ|{'PATH':''});(o/(label+'.log')).write_text(q.stdout+q.stderr)
 assert q.returncode!=0 and not target.exists()
 return label,c,q.stderr.strip()
with concurrent.futures.ThreadPoolExecutor(max_workers=2) as pool:
 for label,c,error in pool.map(trial,[['SIXDEL','SPAN_SNP'],['SPAN_SNP','SIXDEL']]):
  commands.append(c)
  mr=rows(b/(label+'.broad.g.vcf'));fr=rows(b/(label+'.final.vcf'))
  summary[label]={'Broad_merge_rows':len(mr),'Broad_final_rows':fr,'Broad_overlap_merge':[l for l in mr if int(l.split('\t')[1])==536872082],'Rust_merge_error':error,'no_output':True}
report={'Caller':callers,'orders':summary,'Rust_final_tested':False,'public_CLI_changed':False,'scientific_formula_changed':False,'scope':'single six-ploid deletion in one sample, SNP at deleted base in another; no shared-read compound Caller event'}
(o/'results.json').write_text(json.dumps(report,indent=2)+'\n');(o/'commands.json').write_text(json.dumps(commands,indent=2)+'\n');print(json.dumps(report))
