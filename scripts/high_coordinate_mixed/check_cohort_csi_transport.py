"""Synthetic six/twelve multi-contributor transport differential; no scientific oracle input to Rust."""
import argparse,gzip,hashlib,json,os,shutil,subprocess,time
from pathlib import Path
import pysam
p=argparse.ArgumentParser(description=__doc__)
p.add_argument('--native-callers',action='store_true',help='cold-run each engine Caller from original BAM directly to its native indexed output; no pack/index preparation')
p.add_argument('--plain-results',type=Path,required=True)
p.add_argument('--binary',type=Path,required=True)
p.add_argument('--output',type=Path,required=True)
a=p.parse_args();base=json.loads(a.plain_results.read_text());binary=a.binary.resolve();out=a.output.resolve();out.mkdir(exist_ok=False);start=time.monotonic()
sha=lambda p:hashlib.sha256(Path(p).read_bytes()).hexdigest()
assert base['acceptance_complete'] and base['both_sites_multiple'] and base['sample_count'] in (6,12)
assert sha(binary)==base['binary']
if a.native_callers:assert not base.get('fast_callers'),'native acceptance requires cold plain baseline'
r={'complete':False,'native_callers':a.native_callers,'plain_results_sha256':sha(a.plain_results),'binary':sha(binary),'commands':{},'checks':{},'negative':{},'queries':0,'inputs':{}}
def save():r['seconds']=time.monotonic()-start;(out/'results.json').write_text(json.dumps(r,indent=2)+'\n')
def run(label,cmd,success=True):
 q=subprocess.run(cmd,text=True,capture_output=True,env=os.environ|({'PATH':''} if cmd[0]==str(binary) else {}));r['commands'][label]={'argv':cmd,'code':q.returncode};(out/(label+'.log')).write_text(q.stdout+q.stderr);save()
 if success:assert q.returncode==0,(label,q.stderr)
 else:
  target=Path(cmd[cmd.index('-O')+1]);assert q.returncode!=0 and not target.exists(),(label,q.stderr);r['negative'][label]=q.stderr.strip();save()
 return q

def text(path):return gzip.decompress(Path(path).read_bytes()).decode() if str(path).endswith('.gz') else Path(path).read_text()
def scientific(value):return ([l for l in value.splitlines() if l.startswith('#CHROM')],[l for l in value.splitlines() if not l.startswith('#')])
def index(path):run('index-'+path.name,[str(binary),'IndexFeatureFile','-I',str(path),'--rust-index-format','CSI'])
def pack(src,dst,engine,prefix):
 pysam.tabix_compress(str(src),str(dst));assert text(dst)==src.read_text()
 if engine=='Rust':index(dst)
 else:run('index-'+dst.name,prefix+['IndexFeatureFile','-I',str(dst)])
 r['inputs'][str(dst)]=sha(dst);r['inputs'][str(dst)+('.csi' if engine=='Rust' else '.tbi')]=sha(str(dst)+('.csi' if engine=='Rust' else '.tbi'))

def queries(path,engine):
 lines=scientific(text(path))[1];spans=[];points=set()
 for line in lines:
  f=line.split('\t');pos=int(f[1]);end=pos+len(f[3])-1
  for item in f[7].split(';'):
   if item.startswith('END='):end=int(item[4:])
  spans.append((pos,end,line));points.update((max(1,pos-1),pos,end,end+1))
 chrom=lines[0].split('\t')[0]
 with pysam.TabixFile(str(path),index=str(path)+('.csi' if engine=='Rust' else '.tbi')) as tab:
  for pos in sorted(points):
   observed=list(tab.fetch(chrom,pos-1,pos));expected=[line for left,right,line in spans if left<=pos<=right]
   assert observed==expected,(path,pos,observed,expected);r['queries']+=1
 for line in lines:
  assert len(line.split('\t'))==len(scientific(text(path))[0][0].split('\t'))

orders=[k[:-len('-Rust-Combine')] for k in base['commands'] if k.endswith('-Rust-Combine')]
first_commands=None
for oi,tag in enumerate(orders):
 outputs={}
 for engine in ('Broad','Rust'):
  original=base['commands'][tag+'-'+engine+'-Combine'];prefix=original[:original.index('CombineGVCFs')];prefix=[str(binary)] if engine=='Rust' else prefix
  ref=original[original.index('-R')+1];inputs=[]
  for i,arg in enumerate(original):
   if arg=='-V':
    source=Path(original[i+1]);dest=out/f'{oi}-{engine}-{len(inputs)}.g.vcf.gz'
    if a.native_callers:
     candidates=[v for k,v in base['commands'].items() if k.endswith('-'+engine+'-Caller') and v[v.index('-O')+1]==str(source)]
     assert len(candidates)==1,'native cold run requires permutation-specific Caller commands (not fast-callers)'
     caller=candidates[0].copy();caller[:caller.index('HaplotypeCaller')]=prefix
     bam=Path(caller[caller.index('-I')+1]);reference=Path(caller[caller.index('-R')+1])
     assert sha(bam)==base['inputs'][bam.name] and sha(reference)==base['inputs']['reference']
     r['inputs'][str(bam)]=sha(bam);r['inputs'][str(reference)]=sha(reference)
     if engine=='Broad':assert sha(prefix[prefix.index('-jar')+1])==base['inputs']['jar']
     j=caller.index('--create-output-variant-index');del caller[j:j+2]
     if engine=='Rust':
      bundle=out/f'{oi}-{engine}-{len(inputs)}-caller';dest=bundle/'sample.g.vcf.gz';caller[caller.index('-O')+1]=str(bundle);caller+=['--rust-output-bundle','CSI']
     else:caller[caller.index('-O')+1]=str(dest)
     run(f'{oi}-{engine}-{len(inputs)}-Caller',caller)
     assert scientific(text(dest))==scientific(text(source))
     if engine=='Rust':assert text(dest)==text(source)
     r['inputs'][str(dest)]=sha(dest);r['inputs'][str(dest)+('.csi' if engine=='Rust' else '.tbi')]=sha(str(dest)+('.csi' if engine=='Rust' else '.tbi'))
    else:pack(source,dest,engine,prefix)
    queries(dest,engine);inputs.append(dest)
  target=out/f'{oi}-{engine}-merge';merged=target/'merged.g.vcf.gz' if engine=='Rust' else Path(str(target)+'.g.vcf.gz')
  cmd=prefix+['CombineGVCFs','-R',ref]+sum([['-V',str(x)] for x in inputs],[])+['-O',str(target if engine=='Rust' else merged)]
  if engine=='Rust':cmd+=['--rust-experimental','true','--rust-input-mode','rust-pair','--rust-cohort-size',str(base['sample_count']),'--rust-index-format','CSI','--rust-check-csi-association','true','--rust-output-bundle','CSI']
  run(f'{oi}-{engine}-Combine',cmd)
  plain=Path(original[original.index('-O')+1]);assert scientific(text(merged))==scientific(text(plain))
  if engine=='Rust':
   assert text(merged)==text(plain)
   plaincmd=cmd.copy();i=plaincmd.index('--rust-output-bundle');del plaincmd[i:i+2];plaincmd+=['--create-output-variant-index','false'];plainout=out/f'{oi}-merge-from-bgzf.g.vcf';plaincmd[plaincmd.index('-O')+1]=str(plainout);run(f'{oi}-Rust-Combine-plain',plaincmd);assert plainout.read_bytes()==plain.read_bytes()
  queries(merged,engine)
  finaltarget=out/f'{oi}-{engine}-final';final=finaltarget/'final.vcf.gz' if engine=='Rust' else Path(str(finaltarget)+'.vcf.gz')
  geno=prefix+['GenotypeGVCFs','-R',ref,'-V',str(merged),'-O',str(finaltarget if engine=='Rust' else final)]
  if engine=='Rust':geno+=['--rust-experimental','true','--rust-input-mode','rust-pair','--rust-cohort-size',str(base['sample_count']),'--rust-index-format','CSI','--rust-check-csi-association','true','--rust-output-bundle','CSI']
  run(f'{oi}-{engine}-Genotype',geno);original_final=base['commands'][tag+'-'+engine+'-Genotype'];plainfinal=Path(original_final[original_final.index('-O')+1]);assert scientific(text(final))==scientific(text(plainfinal))
  if engine=='Rust':
   assert text(final)==text(plainfinal)
   plaincmd=geno.copy();i=plaincmd.index('--rust-output-bundle');del plaincmd[i:i+2];plaincmd+=['--create-output-variant-index','false'];plainout=out/f'{oi}-final-from-bgzf.vcf';plaincmd[plaincmd.index('-O')+1]=str(plainout);run(f'{oi}-Rust-Genotype-plain',plaincmd);assert plainout.read_bytes()==plainfinal.read_bytes()
  queries(final,engine);outputs[engine]=(scientific(text(merged)),scientific(text(final)))
  if engine=='Rust' and oi==0:first_commands=(cmd,geno,inputs,merged)
 assert outputs['Rust']==outputs['Broad'];r['checks'][tag]={'merged_rows':len(outputs['Rust'][0][1]),'final_rows':len(outputs['Rust'][1][1]),'all_fields_and_sample_headers_equal':True,'rust_decompressed_whole_files_equal_plain':True};save()

if a.native_callers:
 caller=r['commands']['0-Rust-0-Caller']['argv']
 for kind in ('missing-experimental','broken-BAM','existing-sidecar'):
  cmd=caller.copy();target=out/('Caller-'+kind);cmd[cmd.index('-O')+1]=str(target)
  if kind=='missing-experimental':i=cmd.index('--rust-experimental');del cmd[i:i+2]
  elif kind=='existing-sidecar':Path(str(target)+'.csi').write_text('preserve')
  else:
   bam=Path(cmd[cmd.index('-I')+1]);bad=out/'broken.bam';bad.write_bytes(bam.read_bytes()[:-8]);cmd[cmd.index('-I')+1]=str(bad)
  run('Caller-'+kind,cmd,False)
  if kind=='existing-sidecar':assert Path(str(target)+'.csi').read_text()=='preserve'
 race=out/'Caller-race';cmd=caller.copy();cmd[cmd.index('-O')+1]=str(race)
 jobs=[subprocess.Popen(cmd,stdout=subprocess.PIPE,stderr=subprocess.PIPE,env=os.environ|{'PATH':''}) for _ in range(2)]
 codes=[(j.communicate(),j.returncode)[1] for j in jobs];assert codes.count(0)==1 and all(code>=0 for code in codes),codes
 queries(race/'sample.g.vcf.gz','Rust');before={p.name:sha(p) for p in race.iterdir()};q=subprocess.run(cmd,capture_output=True,env=os.environ|{'PATH':''});assert q.returncode and before=={p.name:sha(p) for p in race.iterdir()};r['checks']['Caller-race-no-clobber']=True

combine,genotype,inputs,merged=first_commands
for stage,original,source in [('Combine',combine,inputs[-1]),('Genotype',genotype,merged)]:
 for kind in ('missing-index','bad-index','wrong-contig-index','crc','eof','late-END','wrong-source','truncated-PL','missing-association','missing-experimental','existing-sidecar','parent-file'):
  label=stage+'-'+kind;cmd=original.copy();target=out/label;cmd[cmd.index('-O')+1]=str(target)
  if kind in ('missing-association','missing-experimental'):
   flag='--rust-check-csi-association' if kind=='missing-association' else '--rust-experimental';i=cmd.index(flag);del cmd[i:i+2]
  elif kind=='existing-sidecar':Path(str(target)+'.csi').write_text('preserve')
  elif kind=='parent-file':target.write_text('preserve');target=target/'child';cmd[cmd.index('-O')+1]=str(target)
  else:
   bad=out/(label+'.g.vcf.gz');shutil.copyfile(source,bad);shutil.copyfile(str(source)+'.csi',str(bad)+'.csi')
   if kind=='missing-index':Path(str(bad)+'.csi').unlink()
   elif kind=='bad-index':Path(str(bad)+'.csi').write_bytes(b'broken')
   elif kind=='crc':data=bytearray(bad.read_bytes());data[-36]^=1;bad.write_bytes(data)
   elif kind=='eof':bad.write_bytes(bad.read_bytes()[:-28])
   else:
    raw=text(source)
    if kind=='wrong-contig-index':raw=raw.replace('admissionSynthetic','otherSynthetic')
    else:
     rows=raw.splitlines()
     if kind=='wrong-source':rows=['##source=unsupported' if line.startswith('##source=') else line for line in rows]
     elif kind=='truncated-PL':
      i=next(i for i,line in enumerate(rows) if not line.startswith('#'));f=rows[i].split('\t');keys=f[8].split(':');pl=keys.index('PL');sample=f[-1].split(':');sample[pl]=','.join(sample[pl].split(',')[:-1]);f[-1]=':'.join(sample);rows[i]='\t'.join(f)
     else:
      f=rows[-1].split('\t');f[7]='END='+str(int(f[1])-1);rows[-1]='\t'.join(f)
     raw='\n'.join(rows)+'\n'
    tmp=out/(label+'.plain.g.vcf');tmp.write_text(raw);replacement=out/(label+'.replacement.g.vcf.gz');pysam.tabix_compress(str(tmp),str(replacement))
    if kind=='wrong-contig-index':index(replacement);shutil.copyfile(str(replacement)+'.csi',str(bad)+'.csi')
    else:
     shutil.copyfile(replacement,bad)
     if kind!='late-END':
      index(replacement);shutil.copyfile(str(replacement)+'.csi',str(bad)+'.csi')
   for i,arg in enumerate(cmd):
    if arg=='-V' and cmd[i+1]==str(source):cmd[i+1]=str(bad)
  run(label,cmd,False)
  if kind=='existing-sidecar':assert Path(str(target)+'.csi').read_text()=='preserve'
 # Publication race: exactly one succeeds, and the committed pair is complete.
 race=out/(stage+'-race');cmd=original.copy();cmd[cmd.index('-O')+1]=str(race)
 jobs=[subprocess.Popen(cmd,stdout=subprocess.PIPE,stderr=subprocess.PIPE,env=os.environ|{'PATH':''}) for _ in range(2)]
 codes=[(j.communicate(),j.returncode)[1] for j in jobs];assert codes.count(0)==1 and all(code>=0 for code in codes),codes
 name='merged.g.vcf.gz' if stage=='Combine' else 'final.vcf.gz';queries(race/name,'Rust');before={p.name:sha(p) for p in race.iterdir()};q=subprocess.run(cmd,capture_output=True,env=os.environ|{'PATH':''});assert q.returncode and before=={p.name:sha(p) for p in race.iterdir()};r['checks'][stage+'-race-no-clobber']=True
assert all(sha(path)==digest for path,digest in r['inputs'].items())
assert not list(out.glob('.gatk-workflow-stage-*'))
r['complete']=True;save();print(json.dumps({'checks':r['checks'],'negative':len(r['negative']),'queries':r['queries'],'seconds':r['seconds']}))
