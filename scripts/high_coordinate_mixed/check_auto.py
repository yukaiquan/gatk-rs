"""Offline AF selection + conditional calls; final oracles never enter Rust."""
from pathlib import Path
import argparse,ast,hashlib,json,subprocess
import pysam
p=argparse.ArgumentParser(description=__doc__)
for key in ('workdir','jar','checker','numeric-checker','output'):p.add_argument('--'+key,type=Path,required=True)
a=p.parse_args();out=a.output.resolve();out.mkdir(exist_ok=False);w=a.workdir.resolve()
assert hashlib.file_digest(a.jar.open('rb'),'sha256').hexdigest()=='882e180707e0e6887885853fc486fa54098620fe9a80bdcdaaa655c7e3861365'
def run(cmd,name):
 q=subprocess.run(list(map(str,cmd)),capture_output=True,text=True);(out/(name+'.tsv')).write_text(q.stdout);(out/(name+'.log')).write_text(q.stderr);assert q.returncode==0,q.stderr;return q.stdout
java=run(['java','-cp',a.jar.resolve(),Path(__file__).with_name('SelectionProbe.java').resolve()],'java-numeric')
rust=run([a.numeric_checker.resolve()],'rust-numeric');errors=[];states=[]
for j,r in zip(java.splitlines(),rust.splitlines(),strict=True):
 j=j.split('\t');r=r.split('\t');assert j[:2]==r[:2] and ast.literal_eval(j[4])==ast.literal_eval(r[4]);e=max(abs(float(j[i])-float(r[i])) for i in (2,3));assert e<1e-9;errors.append(e)
 if j[1]=='30':states.append((j[0],ast.literal_eval(j[4])))
assert len({tuple(s[1]) for s in states})>=2,states
files=[w/'audit'/f'{s}-{o}.g.vcf' for s in ('first','second') for o in ('ABC','CBA')]
computed=run([a.checker.resolve(),w/'fixture/ref.fa',*files],'rust-integrated')
expected=[]
for file in files:
 with pysam.VariantFile(str(file)) as f: old={r.pos:r.alleles for r in f}
 with pysam.VariantFile(str(file.with_name(file.name.replace('.g.vcf','.vcf')))) as f:
  for r in f:
   keep=[old[r.pos].index(allele) for allele in r.alleles]
   for name,s in r.samples.items():
    gt='/'.join('.' if v is None else str(v) for v in s['GT']);gq=s.get('GQ');pl=s.get('PL')
    expected.append('\t'.join([file.name,str(r.pos),name,gt,'.' if gq is None else str(gq),'.' if pl is None or all(v is None for v in pl) else ','.join(map(str,pl)),','.join(map(str,r.info['AC'])),str(r.info['AN']),f'{r.qual:.2f}',','.join(map(str,r.info['MLEAC'])),str(keep)]))
assert computed.splitlines()==expected
report={'numeric_comparisons':len(errors),'max_absence_log10_error':max(errors),'tolerance':1e-9,'threshold_30_sets':states,'integrated_sample_comparisons':len(expected),'fields':['automatic retained indices','GT','GQ','PL','AC','AN','QUAL (2 decimals)','MLEAC'],'not_verified':['MLEAF','full INFO','full VCF/CLI','forced alleles','star-only emission','generic low-quality assignment']}
(out/'results.json').write_text(json.dumps(report,indent=2)+'\n');print(json.dumps(report,indent=2))
