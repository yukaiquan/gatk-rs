"""Fresh installed Caller-only comparison for a SNP plus remote reference cluster."""
import argparse,hashlib,json,os,re,subprocess,time
from pathlib import Path
import pysam
p=argparse.ArgumentParser(description=__doc__)
for k in ('case','geometry','binary','jar','output'):p.add_argument('--'+k,type=Path,required=True)
a=p.parse_args();case=a.case.resolve();geom=a.geometry.resolve();binary=a.binary.resolve();jar=a.jar.resolve();out=a.output.resolve()
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
lock=json.loads((case/'results.json').read_text());g=json.loads((geom/'results.json').read_text())
for n,h in g['input_sha256'].items():assert sha(geom/n)==h
for n in ('A.bam','B.bam','C.bam'):assert sha(case/n)==lock['inputs'][n]
assert sha(jar)==lock['inputs']['jar'];ref=geom/'ref.fa';out.mkdir(exist_ok=False);started=time.monotonic()
r={'complete':False,'inputs':lock['inputs'],'binary':sha(binary),'commands':{},'runs':{},'comparisons':{},'negative':{}}
def save():r['seconds']=time.monotonic()-started;(out/'results.json').write_text(json.dumps(r,indent=2)+'\n')
def run(label,cmd):
 q=subprocess.run(cmd,text=True,capture_output=True,env=os.environ|({'PATH':''} if cmd[0]==str(binary) else {}));(out/(label+'.log')).write_text(q.stdout+q.stderr);r['commands'][label]=cmd;r['runs'][label]={'code':q.returncode,'error':q.stderr.strip() if q.returncode else None};save();return q
rows=lambda p:[l for l in p.read_text().splitlines() if not l.startswith('#')]
java=['java','-Xmx512m','-jar',str(jar)]
for sample in ('A','B','C'):
 for impl,prefix in [('Broad',java),('Rust',[str(binary)])]:
  dest=out/(sample+'.'+impl+'.g.vcf');cmd=prefix+['HaplotypeCaller','-R',str(ref),'-I',str(case/(sample+'.bam')),'-L','admissionSynthetic:400-1750','-ERC','GVCF','--create-output-variant-index','false','-O',str(dest)]
  if impl=='Broad':cmd+=['--assembly-region-out',str(out/(sample+'.regions.igv')),'--debug-assembly','true','--verbosity','DEBUG']
  else:cmd+=['--rust-experimental','true']+(['--rust-reference-only','true'] if sample=='C' else [])
  q=run(sample+'-'+impl,cmd)
  if q.returncode:assert not dest.exists()
  assert q.returncode==0,q.stderr
 if sample!='C':assert '##source=gatk-rust-snp-remote-reference-development-v1' in (out/(sample+'.Rust.g.vcf')).read_text().splitlines()
 x,y=rows(out/(sample+'.Rust.g.vcf')),rows(out/(sample+'.Broad.g.vcf'))
 r['comparisons'][sample]={'counts':[len(x),len(y)],'equal':x==y,'first_difference':next(({'row':i+1,'Rust':v,'Broad':w} for i,(v,w) in enumerate(zip(x,y)) if v!=w),None),'Rust':x,'Broad':y};save();assert x==y
 with pysam.VariantFile(str(out/(sample+'.Rust.g.vcf'))) as v:assert len(list(v))==len(x)
 log=(out/(sample+'-Broad.log')).read_text();r['comparisons'][sample]['assembly_trace']=[l for l in log.splitlines() if 'Assembling admissionSynthetic:' in l or 'Trimmed region to admissionSynthetic:' in l]
 # Coverage and zero-depth signatures retain every block, not only variant rows.
 r['comparisons'][sample]['blocks']=[{'start':int(c[1]),'end':int(c[7].split('=')[1]),'sample':c[9]} for c in (line.split('\t') for line in x) if c[4]=='<NON_REF>']
# Mutate only raw synthetic reads; no oracle rows are used as inputs.
with pysam.FastaFile(str(ref)) as fa:bases=fa.fetch(fa.references[0])
for label in ('near-padding-reference','remote-mismatch','remote-insertion','third-reference-cluster'):
 destbam=out/(label+'.bam')
 with pysam.AlignmentFile(str(case/'A.bam')) as src:
  header=src.header.to_dict();reads=list(src)
 remote=[x for x in reads if x.reference_start>1000]
 for i,x in enumerate(remote):
  seq=x.query_sequence;quality=list(x.query_qualities)
  if label=='near-padding-reference':
   x.reference_start-=700;seq=bases[x.reference_start:x.reference_start+len(seq)]
  elif label=='remote-mismatch':seq=seq[:40]+next(b for b in 'ACGT' if b!=seq[40])+seq[41:]
  elif label=='remote-insertion':seq=seq[:40]+'A'+seq[40:];quality.insert(40,40);x.cigartuples=[(0,40),(1,1),(0,len(seq)-41)]
  elif label=='third-reference-cluster' and i%2==0:
   x.reference_start-=400;seq=bases[x.reference_start:x.reference_start+len(seq)]
  x.query_sequence=seq;x.query_qualities=quality
 with pysam.AlignmentFile(str(destbam),'wb',header=header) as dst:
  for x in sorted(reads,key=lambda x:x.reference_start):dst.write(x)
 pysam.index(str(destbam));cmd=r['commands']['A-Rust'].copy();cmd[cmd.index('-I')+1]=str(destbam);dest=out/(label+'.g.vcf');cmd[cmd.index('-O')+1]=str(dest)
 q=run(label,cmd);assert q.returncode!=0 and not dest.exists(),label;r['negative'][label]=q.stderr.strip();save()
bad=out/'truncated.bam';bad.write_bytes((case/'A.bam').read_bytes()[:100]);cmd=r['commands']['A-Rust'].copy();cmd[cmd.index('-I')+1]=str(bad);dest=out/'truncated.g.vcf';cmd[cmd.index('-O')+1]=str(dest);q=run('truncated',cmd);assert q.returncode!=0 and not dest.exists();r['negative']['truncated']=q.stderr.strip()
cmd=r['commands']['A-Rust'];dest=Path(cmd[cmd.index('-O')+1]);before=sha(dest);q=run('existing-output',cmd);assert q.returncode!=0 and sha(dest)==before
cmd=cmd[:-2];cmd[cmd.index('-O')+1]=str(out/'default.g.vcf');q=run('default',cmd);assert q.returncode!=0 and not (out/'default.g.vcf').exists()
r['complete']=True;save();print(json.dumps({'comparisons':{k:{x:y for x,y in v.items() if x not in ('Rust','Broad','blocks','assembly_trace')} for k,v in r['comparisons'].items()},'negative':r['negative'],'seconds':r['seconds']}))
