"""Independent three-sample/two-locus CLI differential; no oracle inference input."""
import argparse, hashlib, json, os, subprocess, time
from pathlib import Path
import pysam
p=argparse.ArgumentParser(description=__doc__)
for name in ('case','binary','jar','output'): p.add_argument('--'+name,type=Path,required=True)
a=p.parse_args(); case=a.case.resolve(); binary=a.binary.resolve(); jar=a.jar.resolve(); out=a.output.resolve()
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
lock=json.loads((case/'results.json').read_text())
for name,digest in lock['input_sha256'].items(): assert sha(case/name)==digest
assert sha(jar)=='882e180707e0e6887885853fc486fa54098620fe9a80bdcdaaa655c7e3861365'
out.mkdir(exist_ok=False); start=time.monotonic(); ref=case/'ref.fa'; sites=lock['events']; assert len(sites)==2
r={'complete':False,'inputs':{'reference':sha(ref),'parent_bam':sha(case/'reads.bam'),'binary':sha(binary),'jar':sha(jar)},'sites':sites,'commands':{},'runs':{},'comparisons':{}}
def save():
 r['seconds']=time.monotonic()-start;(out/'results.json').write_text(json.dumps(r,indent=2)+'\n')
def rows(path):return [l for l in path.read_text().splitlines() if not l.startswith('#')]
def run(label,cmd):
 q=subprocess.run(cmd,text=True,capture_output=True,env=os.environ|({'PATH':''} if cmd[0]==str(binary) else {}));(out/(label+'.log')).write_text(q.stdout+q.stderr)
 dest=Path(cmd[cmd.index('-O')+1]);r['commands'][label]=cmd;r['runs'][label]={'code':q.returncode,'error':q.stderr.strip() if q.returncode else None,'output_exists':dest.exists()}
 if q.returncode:assert not dest.exists()
 else:r['runs'][label]['rows']=rows(dest)
 save();return q.returncode
# Preserve original geometries and qualities. Only select evidence roles from raw synthetic reads.
for sample,variant_cluster,omit in [('A',0,None),('B',1,None),('C',None,1)]:
 bam=out/(sample+'.bam')
 with pysam.AlignmentFile(str(case/'reads.bam')) as src,pysam.FastaFile(str(ref)) as fa:
  h=src.header.to_dict();h['RG']=[{'ID':sample,'SM':sample,'PL':'ILLUMINA'}]
  with pysam.AlignmentFile(str(bam),'wb',header=h) as dst:
   for read in src:
    clusters=[i for i,pos in enumerate(sites) if read.reference_start<=pos-1<read.reference_end];assert len(clusters)==1
    cluster=clusters[0]
    if cluster==omit:continue
    assert read.cigartuples==[(0,read.query_length)]
    if cluster!=variant_cluster:
     quality=read.query_qualities;read.query_sequence=fa.fetch(read.reference_name,read.reference_start,read.reference_end);read.query_qualities=quality
    read.query_name=sample+'_'+read.query_name;read.set_tag('RG',sample)
    for tag in ('MD','NM'):
     if read.has_tag(tag):read.set_tag(tag,None)
    dst.write(read)
 pysam.index(str(bam));r['inputs'][sample+'.bam']=sha(bam);r['inputs'][sample+'.bam.bai']=sha(Path(str(bam)+'.bai'))
java=['java','-Xmx512m','-jar',str(jar)];region='admissionSynthetic:400-1750'
for sample in ('A','B','C'):
 for impl,prefix in [('Broad',java),('Rust',[str(binary)])]:
  cmd=prefix+['HaplotypeCaller','-R',str(ref),'-I',str(out/(sample+'.bam')),'-L',region,'-ERC','GVCF','--create-output-variant-index','false','-O',str(out/(sample+'.'+impl+'.g.vcf'))]
  if impl=='Rust':cmd+=['--rust-experimental','true']+(['--rust-reference-only','true'] if sample=='C' else [])
  code=run(sample+'-'+impl+'-Caller',cmd);assert impl!='Broad' or code==0
 if (out/(sample+'.Rust.g.vcf')).exists():
  x,y=rows(out/(sample+'.Rust.g.vcf')),rows(out/(sample+'.Broad.g.vcf'));r['comparisons'][sample+'-Caller']={'equal':x==y,'counts':[len(x),len(y)],'first_difference':next(({'row':i+1,'Rust':v,'Broad':w} for i,(v,w) in enumerate(zip(x,y)) if v!=w),None)}
for order in [('A','B','C'),('C','B','A')]:
 tag='-'.join(order)
 for impl,prefix in [('Broad',java),('Rust',[str(binary)])]:
  inputs=[out/(sample+'.'+impl+'.g.vcf') for sample in order]
  if not all(p.exists() for p in inputs):r['runs'][tag+'-'+impl+'-Combine']={'blocked_by':'Caller'};continue
  merged=out/(tag+'.'+impl+'.g.vcf');extra=['--rust-experimental','true','--rust-three-sample','true','--rust-input-mode','rust-pair'] if impl=='Rust' else []
  code=run(tag+'-'+impl+'-Combine',prefix+['CombineGVCFs','-R',str(ref)]+sum([['-V',str(p)] for p in inputs],[])+['-O',str(merged),'--create-output-variant-index','false']+extra)
  assert impl!='Broad' or code==0
  if code:continue
  code=run(tag+'-'+impl+'-Genotype',prefix+['GenotypeGVCFs','-R',str(ref),'-V',str(merged),'-O',str(out/(tag+'.'+impl+'.vcf')),'--create-output-variant-index','false']+extra);assert impl!='Broad' or code==0
 for stage,suffix in [('Combine','.g.vcf'),('Genotype','.vcf')]:
  x,y=out/(tag+'.Rust'+suffix),out/(tag+'.Broad'+suffix)
  if x.exists():r['comparisons'][tag+'-'+stage]={'equal':rows(x)==rows(y),'counts':[len(rows(x)),len(rows(y))]}
 final=out/(tag+'.Broad.vcf')
 with pysam.VariantFile(str(final)) as v:
  records=list(v);assert [x.pos for x in records]==sites
  assert records[0].samples['C']['GT']==(0,0) and records[1].samples['C']['GT']==(None,None)
  assert records[0].samples['A']['GT']==(0,1) and records[1].samples['B']['GT']==(0,1)
# Guard regression: no partial products and no overwrite of the successful control.
for sample in ('A','B'):
 assert r['runs'][sample+'-Rust-Caller']['code']==2
 assert r['runs'][sample+'-Rust-Caller']['error']=='ERROR: heterozygous site with all reads selected required'
assert r['comparisons']['C-Caller']['equal']
assert rows(out/'A-B-C.Broad.vcf')==rows(out/'C-B-A.Broad.vcf')
cmd=r['commands']['C-Rust-Caller'];dest=Path(cmd[cmd.index('-O')+1]);before=sha(dest)
q=subprocess.run(cmd,text=True,capture_output=True,env=os.environ|{'PATH':''})
assert q.returncode!=0 and sha(dest)==before
r['no_clobber']={'code':q.returncode,'error':q.stderr.strip(),'unchanged':True}
r['complete']=True;r['scope']='CLI differential, not a compatibility claim; no Rust stage consumes Broad products.';save()
print(json.dumps({'comparisons':r['comparisons'],'runs':{k:{x:y for x,y in v.items() if x!='rows'} for k,v in r['runs'].items()},'seconds':r['seconds']},indent=2))
