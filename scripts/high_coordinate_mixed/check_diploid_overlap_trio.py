"""Cold artificial overlap trio differential; --record-blocker preserves a rejected stage, not acceptance."""
import argparse, hashlib, json, os, subprocess, sys, time
from pathlib import Path
import pysam
p=argparse.ArgumentParser(description=__doc__)
for k in ('binary','jar','output'):p.add_argument('--'+k,type=Path,required=True)
p.add_argument('--record-blocker',action='store_true',help='record a Rust stage rejection; full_chain_exact remains false')
p.add_argument('--reference-coverage',choices=['both','anchor-only','snp-only'],default='both',help='synthetic third BAM coverage, without editing any gVCF')
a=p.parse_args();out=a.output.resolve();out.mkdir(exist_ok=False);binary=a.binary.resolve();jar=a.jar.resolve();start=time.monotonic()
sha=lambda p:hashlib.sha256(Path(p).read_bytes()).hexdigest()
# Reuse the existing independent BAM-to-Caller driver and retain its two-sample regression.
cmd=[sys.executable,str(Path(__file__).with_name('check_diploid_overlap_callers.py')),'--enable-deletion','--enable-joint','--binary',str(binary),'--jar',str(jar),'--output',str(out/'pair')]
q=subprocess.run(cmd,capture_output=True,text=True);(out/'pair.log').write_text(q.stdout+q.stderr);assert q.returncode==0,q.stderr
pair=out/'pair';base=json.loads((pair/'results.json').read_text());assert base['full_plain_chain_exact'];ref=pair/'ref.fa'
with pysam.FastaFile(str(ref)) as f:genome=f.fetch('chr1')
header={'HD':{'VN':'1.6','SO':'coordinate'},'SQ':[{'SN':'chr1','LN':len(genome)}],'RG':[{'ID':'ref','SM':'C','PL':'ILLUMINA'}]}
with pysam.AlignmentFile(str(out/'C.bam'),'wb',header=header) as dst:
 for i in range(8):
  for replicate in range(2):
   begin=(451 if a.reference_coverage=='snp-only' else 330)+i;end=451 if a.reference_coverage=='anchor-only' else begin+185
   read=pysam.AlignedSegment();read.query_name=f'ref{i}_{replicate}';read.flag=0;read.reference_id=0;read.reference_start=begin;read.mapping_quality=60;read.cigartuples=[(0,end-begin)];read.query_sequence=genome[begin:end];read.query_qualities=[40]*(end-begin);read.set_tag('RG','ref');dst.write(read)
pysam.index(str(out/'C.bam'))
r={'complete':False,'full_chain_exact':False,'pair_regression_exact':True,'reference_coverage':a.reference_coverage,'binary_sha256':sha(binary),'jar_sha256':sha(jar),'inputs':{'C.bam':sha(out/'C.bam'),'C.bam.bai':sha(out/'C.bam.bai'),'pair_results':sha(pair/'results.json')},'commands':{},'comparisons':{},'orders':{},'source_hashes':{str(f.relative_to(out)):sha(f) for f in [ref,pair/'ref.fa.fai',pair/'ref.dict',pair/'A.bam',pair/'A.bam.bai',pair/'B.bam',pair/'B.bam.bai',out/'C.bam',out/'C.bam.bai']}}
def save():r['seconds']=time.monotonic()-start;(out/'results.json').write_text(json.dumps(r,indent=2)+'\n')
def run(label,cmd):
 q=subprocess.run(cmd,capture_output=True,text=True,env=os.environ|({'PATH':''} if cmd[0]==str(binary) else {}));(out/(label+'.log')).write_text(q.stdout+q.stderr);r['commands'][label]={'argv':cmd,'exit':q.returncode,'stderr':q.stderr if q.returncode else None};save();return q

def rows(path):return [l for l in path.read_text().splitlines() if not l.startswith('#')]
def compare(label,rust,broad):
 x,y=rows(rust),rows(broad);head=lambda p:next(l for l in p.read_text().splitlines() if l.startswith('#CHROM'))
 first=next(({'line':i+1,'Rust':u,'Broad':v}for i,(u,v)in enumerate(zip(x,y))if u!=v),None)
 if first is None and len(x)!=len(y):first={'count_difference':[len(x),len(y)]}
 r['comparisons'][label]={'counts':[len(x),len(y)],'exact':x==y and head(rust)==head(broad),'first_difference':first,'sample_header_equal':head(rust)==head(broad)};save();return r['comparisons'][label]['exact']
with pysam.AlignmentFile(str(out/'C.bam')) as reads:
 covered=[sum(read.reference_start<=pos<read.reference_end for read in reads.fetch('chr1',pos,pos+1)) for pos in (450,451)]
assert covered=={'both':[16,16],'anchor-only':[16,0],'snp-only':[0,2]}[a.reference_coverage]
r['raw_reference_depth_at_events']=covered;save()
java=['java','-Xmx512m','-jar',str(jar)]
for engine,prefix in [('Broad',java),('Rust',[str(binary)])]:
 target=out/(engine+'.C.g.vcf');cmd=prefix+['HaplotypeCaller','-R',str(ref),'-I',str(out/'C.bam'),'-L','chr1:300-610','-ERC','GVCF','-O',str(target),'--create-output-variant-index','false']
 if engine=='Rust':cmd+=['--rust-experimental','true','--rust-reference-only','true']
 q=run(engine+'-C-Caller',cmd);assert q.returncode==0,(engine,q.stderr)
assert compare('C-Caller',out/'Rust.C.g.vcf',out/'Broad.C.g.vcf')
for order in ['ABC','CBA']:
 r['orders'][order]={}
 for engine,prefix in [('Broad',java),('Rust',[str(binary)])]:
  target=out/(order+'.'+engine+'.merged.g.vcf');inputs=[out/(engine+'.C.g.vcf') if s=='C' else pair/(s+'.'+engine+'.g.vcf') for s in order]
  cmd=prefix+['CombineGVCFs','-R',str(ref)]+sum([['-V',str(f)]for f in inputs],[])+['-O',str(target),'--create-output-variant-index','false']
  if engine=='Rust':cmd+=['--rust-experimental','true','--rust-input-mode','rust-pair','--rust-single-deletion','true','--rust-three-sample','true']
  q=run(order+'-'+engine+'-Combine',cmd)
  if q.returncode:
   assert engine=='Rust' and not target.exists();r['orders'][order]['first_blocker']=q.stderr.strip();continue
  if engine=='Rust':assert compare(order+'-Combine',target,out/(order+'.Broad.merged.g.vcf'))
  final=out/(order+'.'+engine+'.final.vcf');cmd=prefix+['GenotypeGVCFs','-R',str(ref),'-V',str(target),'-O',str(final),'--create-output-variant-index','false']
  if engine=='Rust':cmd+=['--rust-experimental','true','--rust-input-mode','rust-pair','--rust-single-deletion','true','--rust-three-sample','true']
  q=run(order+'-'+engine+'-Genotype',cmd)
  if q.returncode:
   assert engine=='Rust' and not final.exists();r['orders'][order]['first_blocker']=q.stderr.strip();continue
  if engine=='Rust':assert compare(order+'-Genotype',final,out/(order+'.Broad.final.vcf'))
  r['orders'][order][engine]={'merge_rows':len(rows(target)),'final_rows':rows(final)};save()
# Exercise the admitted third track through the installed Combine entry point.
if all(r['comparisons'].get(o+'-Combine',{}).get('exact',False) for o in ['ABC','CBA']):
 r['combine_negative']={}
 for kind in ['duplicate-sample','source','flat-reference','reference-PL','reference-MIN_DP','late-record','coverage-end','missing-input','existing-output','sidecar']:
  cmd=r['commands']['ABC-Rust-Combine']['argv'].copy();target=out/('negative-trio-'+kind+'.g.vcf');cmd[cmd.index('-O')+1]=str(target)
  if kind=='existing-output':target.write_text('preserve')
  elif kind=='sidecar':Path(str(target)+'.csi').write_text('preserve')
  elif kind=='missing-input':i=cmd.index(str(out/'Rust.C.g.vcf'));del cmd[i-1:i+1]
  else:
   lines=(out/'Rust.C.g.vcf').read_text().splitlines()
   if kind=='duplicate-sample':lines=[l.replace('FORMAT\tC','FORMAT\tA') if l.startswith('#CHROM') else l for l in lines]
   elif kind=='source':lines=[l.replace('gatk-rust-reference-only-development','unknown') for l in lines]
   elif kind=='late-record':lines[-1]=lines[-1].rsplit(':',1)[0]
   else:
    for i,line in enumerate(lines):
     if line.startswith('#'):continue
     f=line.split('\t');v=f[9].split(':')
     if kind=='flat-reference':v=['0/0','0','0','0','0,0,0']
     elif kind=='reference-PL':v[-1]='0,1,2'
     elif kind=='reference-MIN_DP':v[-2]=str(int(v[-2])+1)
     elif kind=='coverage-end':
      if i!=len(lines)-1:continue
      f[7]='END='+str(int(f[7].split('=')[1])-1)
     f[9]=':'.join(v);lines[i]='\t'.join(f)
   bad=out/('negative-'+kind+'.g.vcf');bad.write_text('\n'.join(lines)+'\n');cmd[cmd.index(str(out/'Rust.C.g.vcf'))]=str(bad)
  q=run('negative-trio-'+kind,cmd);assert q.returncode!=0,kind
  assert target.read_text()=='preserve' if kind=='existing-output' else not target.exists()
  if kind=='sidecar':assert Path(str(target)+'.csi').read_text()=='preserve'
  r['combine_negative'][kind]=q.stderr.strip();save()

if all(r['comparisons'].get(o+'-Genotype',{}).get('exact',False) for o in ['ABC','CBA']):
 r['genotype_negative']={}
 for kind in ['source','duplicate-sample','reference-PL','reference-MIN_DP','zero-reference','anchor-PL','anchor-GQ','anchor-AD','star-PL','star-AD','missing-star','wrong-span','late-record','wrong-reference','old-mode','bundle','existing-output','sidecar']:
  cmd=r['commands']['ABC-Rust-Genotype']['argv'].copy();target=out/('negative-joint-'+kind+'.vcf');cmd[cmd.index('-O')+1]=str(target)
  if kind=='existing-output':target.write_text('preserve')
  elif kind=='sidecar':Path(str(target)+'.csi').write_text('preserve')
  elif kind=='wrong-reference':cmd[cmd.index('-R')+1]=str(pair/'wrong.fa')
  elif kind=='old-mode':i=cmd.index('--rust-single-deletion');del cmd[i:i+2]
  elif kind=='bundle':i=cmd.index('--create-output-variant-index');del cmd[i:i+2];cmd+=['--rust-output-bundle','CSI']
  else:
   lines=(out/'ABC.Rust.merged.g.vcf').read_text().splitlines()
   if kind=='source':lines=[l.replace('gatk-rust-native-combine-deletion-overlap-dev-v1','unknown') for l in lines]
   elif kind=='duplicate-sample':lines=[l.replace('FORMAT\tA\tB\tC','FORMAT\tA\tB\tA') if l.startswith('#CHROM') else l for l in lines]
   elif kind=='late-record':lines[-1]=lines[-1].rsplit(':',1)[0]
   else:
    events=[i for i,l in enumerate(lines) if not l.startswith('#') and l.split('\t')[4]!='<NON_REF>'];i=events[0] if kind.startswith('anchor-') else events[-1];f=lines[i].split('\t');keys=f[8].split(':')
    if kind=='missing-star':f[4]=f[4].replace(',*','')
    elif kind=='wrong-span':f[1]=str(int(f[1])+1)
    else:
     j=11 if kind.startswith(('reference','anchor-')) or kind=='zero-reference' else 9;v=f[j].split(':')
     if kind=='anchor-GQ':v[keys.index('GQ')]=str(int(v[keys.index('GQ')])+1)
     elif kind=='anchor-AD':v[keys.index('AD')]='0,0,0'
     elif kind=='reference-MIN_DP':v[keys.index('MIN_DP')]=str(int(v[keys.index('DP')])+1)
     elif kind=='zero-reference':v=['./.','.','0','0','0',','.join(['0']*10)]
     else:
      k=keys.index('AD' if kind=='star-AD' else 'PL');values=v[k].split(',');values[-1]=str(int(values[-1])+1);v[k]=','.join(values)
     f[j]=':'.join(v)
    lines[i]='\t'.join(f)
   bad=out/('bad-joint-'+kind+'.g.vcf');bad.write_text('\n'.join(lines)+'\n');cmd[cmd.index('-V')+1]=str(bad)
  q=run('negative-joint-'+kind,cmd);assert q.returncode!=0,kind
  assert target.read_text()=='preserve' if kind=='existing-output' else not target.exists()
  if kind=='sidecar':assert Path(str(target)+'.csi').read_text()=='preserve'
  r['genotype_negative'][kind]=q.stderr.strip();save()

# Preserve observed per-stage evidence; raw BAM coverage is not gVCF block confidence.
r['third_sample_evidence']={}
for engine in ['Broad','Rust']:
 for order in ['ABC','CBA']:
  for stage,path in [('Caller',out/(engine+'.C.g.vcf')),('Combine',out/(order+'.'+engine+'.merged.g.vcf')),('Genotype',out/(order+'.'+engine+'.final.vcf'))]:
   if not path.exists():continue
   lines=path.read_text().splitlines();names=next(l for l in lines if l.startswith('#CHROM')).split('\t')[9:];sample=9+names.index('C');found=[]
   for line in lines:
    if line.startswith('#'):continue
    f=line.split('\t');info=dict(x.split('=',1) for x in f[7].split(';') if '=' in x);pos=int(f[1]);end=int(info.get('END',pos+len(f[3])-1))
    if pos<=452 and end>=451:
     fields=dict(zip(f[8].split(':'),f[sample].split(':')));found.append({'POS':pos,'END':end,'REF':f[3],'ALT':f[4],'QUAL':f[5],'INFO':info,'sample':fields})
     if stage=='Genotype':
      called=sum(len(gt.split('/')) for v in f[9:] if '.' not in (gt:=v.split(':')[0]))
      assert int(info['AN'])==called
   r['third_sample_evidence'][engine+'-'+order+'-'+stage]=found
save()

assert all(sha(out/name)==digest for name,digest in r['source_hashes'].items())
r['full_chain_exact']=all(r['comparisons'].get(o+'-Genotype',{}).get('exact',False)for o in ['ABC','CBA']);r['complete']=True;r['record_blocker']=a.record_blocker;save();assert r['full_chain_exact'] or a.record_blocker, 'Rust trio not accepted; rerun with --record-blocker only to retain diagnostic evidence';print(json.dumps({'comparisons':r['comparisons'],'orders':r['orders'],'full_chain_exact':r['full_chain_exact']}))
