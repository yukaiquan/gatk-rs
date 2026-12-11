"""Offline merge from locked single-sample Caller files, never from an oracle merged file."""
import argparse,hashlib,json,subprocess
from pathlib import Path
import pysam
p=argparse.ArgumentParser(description=__doc__)
for k in ('workdir','merger','genotyper','output'):p.add_argument('--'+k,type=Path,required=True)
a=p.parse_args();w=a.workdir.resolve();out=a.output.resolve()
for filename in ('fields-fixture-sha256.json','merge-single-sha256.json'):
 for n,h in json.loads(Path(__file__).with_name(filename).read_text()).items():
  with (w/n).open('rb') as f:assert hashlib.file_digest(f,'sha256').hexdigest()==h,n
out.mkdir(exist_ok=False)
def merge(inputs,target):
 return subprocess.run([str(a.merger.resolve()),str(w/'fixture/ref.fa'),'artificialHigh','1145','1190',*map(str,inputs),str(target)],capture_output=True,text=True)
def data(p):return [l for l in p.read_text().splitlines() if not l.startswith('#')]
reports=[]
for role in ('first','second'):
 for order in ('ABC','CBA'):
  name=f'{role}-{order}';inputs=[w/'audit'/f'{role}-{s}.g.vcf' for s in order];m=out/f'{name}.g.vcf'
  q=merge(inputs,m);assert q.returncode==0,q.stderr
  assert data(m)==data(w/'audit'/f'{name}.g.vcf'),name
  with pysam.VariantFile(str(m)) as f:assert len(list(f))==6
  v=out/f'{name}.vcf';q=subprocess.run([str(a.genotyper.resolve()),'--vcf',str(w/'fixture/ref.fa'),str(m),str(v)],capture_output=True,text=True);assert q.returncode==0,q.stderr
  with pysam.VariantFile(str(v)) as r,pysam.VariantFile(str(w/'audit'/f'{name}.vcf')) as b:
   for x,y in zip(r,b,strict=True):
    assert (x.contig,x.pos,x.alleles,x.id,tuple(x.filter))==(y.contig,y.pos,y.alleles,y.id,tuple(y.filter));assert abs(x.qual-y.qual)<1e-5
    assert set(x.info)==set(y.info)
    for k in x.info:
     xv=x.info[k];yv=y.info[k];xv=xv if isinstance(xv,tuple) else (xv,);yv=yv if isinstance(yv,tuple) else (yv,)
     for aa,bb in zip(xv,yv,strict=True):assert abs(aa-bb)<=(0.0005001 if k in ('AF','MLEAF') else 1e-5),(k,aa,bb)
    for s in x.samples:
     for k in ('GT','AD','DP','GQ','PL'):assert x.samples[s].get(k)==y.samples[s].get(k),(s,k)
  old=m.read_bytes();q=merge(inputs,m);assert q.returncode!=0 and m.read_bytes()==old
  reports.append({'case':name,'merged_rows_exact':6,'final_records_all_fields':2,'literal_final_equal':data(v)==data(w/'audit'/f'{name}.vcf')})
# Late, format-correct END gap plus malformed PL and metadata failures: none publish.
base=(w/'audit/first-A.g.vcf').read_text();lines=base.splitlines();last=len(lines)-1
mutations={}
x=lines.copy();f=x[last].split('\t');f[7]='END=1189';x[last]='\t'.join(f);mutations['late-coverage']='\n'.join(x)+'\n'
x=lines.copy();f=x[last].split('\t');s=f[9].split(':');s[-1]=','.join(s[-1].split(',')[:-1]);f[9]=':'.join(s);x[last]='\t'.join(f);mutations['late-PL']='\n'.join(x)+'\n'
mutations['wrong-dictionary']=base.replace('##contig=<ID=artificialHigh,length=2000>','##contig=<ID=artificialHigh,length=1999>')
mutations['wrong-source']=base.replace('##source=HaplotypeCaller','##source=Unknown')
x=lines.copy();f=x[last].split('\t');f[3]='A' if f[3]!='A' else 'C';x[last]='\t'.join(f);mutations['late-REF']='\n'.join(x)+'\n'
for name,text in mutations.items():
 source=out/f'{name}.input';source.write_text(text);target=out/f'{name}.must-not-exist';q=merge([source,w/'audit/first-B.g.vcf',w/'audit/first-C.g.vcf'],target);assert q.returncode!=0 and not target.exists(),name;(out/f'{name}.log').write_text(q.stderr)
q=merge([w/'audit/first-A.g.vcf']*3,out/'duplicates.must-not-exist');assert q.returncode!=0 and not (out/'duplicates.must-not-exist').exists()
# Same valid event in two distinct columns is intentionally not yet admitted.
extra=out/'extra-contributor.input';extra.write_text(base.replace('\tFORMAT\tA\n','\tFORMAT\tD\n'))
target=out/'extra-contributor.must-not-exist'
q=merge([w/'audit/first-A.g.vcf',extra,w/'audit/first-C.g.vcf'],target)
assert q.returncode!=0 and not target.exists() and 'multiple contributors' in q.stderr
(out/'extra-contributor.log').write_text(q.stderr)
report={'cases':reports,'negative_checks':list(mutations)+['duplicate samples','extra concrete contributor','existing output x4'],'htslib':pysam.__samtools_version__,'input_producer':'Broad HaplotypeCaller 4.7.0.0','rust':'offline merge -> separately reopened offline genotype; not public CLI or Rust Caller'}
(out/'results.json').write_text(json.dumps(report,indent=2)+'\n');print(json.dumps(report))
