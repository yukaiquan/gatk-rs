"""Exact locked new same-ALT merge oracle and semantic final VCF comparison."""
import argparse,hashlib,json,subprocess
from pathlib import Path
import pysam
p=argparse.ArgumentParser(description=__doc__)
for k in ('workdir','merger','genotyper','output'):p.add_argument('--'+k,type=Path,required=True)
a=p.parse_args();w=a.workdir.resolve();o=a.output.resolve()
for n,h in json.loads(Path(__file__).with_name('same-alt-sha256.json').read_text()).items():assert hashlib.sha256((w/n).read_bytes()).hexdigest()==h,n
o.mkdir(exist_ok=False)
def merge(inputs,target):return subprocess.run([str(a.merger.resolve()),str(w/'ref.fa'),'artificialHigh','1145','1190',*map(str,inputs),str(target)],capture_output=True,text=True)
def rows(p):return [l for l in p.read_text().splitlines() if not l.startswith('#')]
for order in ['ABC','CBA']:
 inputs=[w/(s+'.g.vcf') for s in order];m=o/(order+'.g.vcf');q=merge(inputs,m);assert q.returncode==0,q.stderr
 assert rows(m)==rows(w/(order+'.g.vcf'))
 v=o/(order+'.vcf');q=subprocess.run([str(a.genotyper.resolve()),'--vcf',str(w/'ref.fa'),str(m),str(v)],capture_output=True,text=True);assert q.returncode==0,q.stderr
 with pysam.VariantFile(str(v)) as r,pysam.VariantFile(str(w/(order+'.vcf'))) as b:
  actual=list(r);expected=list(b);assert len(actual)==len(expected)==1
  for x,y in zip(actual,expected):
   assert (x.contig,x.pos,x.alleles,x.id,tuple(x.filter))==(y.contig,y.pos,y.alleles,y.id,tuple(y.filter));assert abs(x.qual-y.qual)<1e-5;assert set(x.info)==set(y.info)
   for k in x.info:
    xx=x.info[k];yy=y.info[k];xx=xx if isinstance(xx,tuple) else (xx,);yy=yy if isinstance(yy,tuple) else (yy,)
    assert len(xx)==len(yy)
    for u,vv in zip(xx,yy):assert abs(u-vv)<=(0.0005001 if k in ['AF','MLEAF'] else 1e-5),(k,u,vv)
   for s in x.samples:
    for k in ['GT','AD','DP','GQ','PL']:assert x.samples[s][k]==y.samples[s][k]
 with pysam.VariantFile(str(m)) as f:assert len(list(f))==3
 old=m.read_bytes();q=merge(inputs,m);assert q.returncode!=0 and m.read_bytes()==old
base=(w/'B.g.vcf').read_text();lines=base.splitlines();i=next(i for i,l in enumerate(lines) if not l.startswith('#') and l.split('\t')[4]!='<NON_REF>');mutations={}
for name in ['different-ALT','missing-raw-MQ','nonfinite-rank','late-coverage']:
 x=lines.copy();f=x[i].split('\t')
 if name=='different-ALT':f[4]='C,<NON_REF>'
 if name=='missing-raw-MQ':f[7]=';'.join(v for v in f[7].split(';') if not v.startswith('RAW_MQandDP='))
 if name=='nonfinite-rank':f[7]=';'.join('ReadPosRankSum=NaN' if v.startswith('ReadPosRankSum=') else v for v in f[7].split(';'))
 x[i]='\t'.join(f)
 if name=='late-coverage':x[-1]=x[-1].replace('END=1190','END=1189')
 mutations[name]='\n'.join(x)+'\n'
for name,t in mutations.items():
 source=o/(name+'.input');source.write_text(t);target=o/(name+'.must-not-exist');q=merge([w/'A.g.vcf',source,w/'C.g.vcf'],target);assert q.returncode!=0 and not target.exists(),name;(o/(name+'.log')).write_text(q.stderr)
r={'orders':['ABC','CBA'],'merged_rows_exact':6,'final_records_all_fields':2,'literal_final_rows_match':False,'htslib':pysam.__samtools_version__,'DP':72,'RAW_MQandDP':[168000,54],'MQ':55.78,'ReadPosRankSum':-0.292,'negative':list(mutations)+['existing output x2'],'producer':'actual Broad Caller 4.7.0.0; not Rust Caller'}
(o/'results.json').write_text(json.dumps(r,indent=2)+'\n');print(json.dumps(r))
