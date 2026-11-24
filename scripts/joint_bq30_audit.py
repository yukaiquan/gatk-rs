#!/usr/bin/env python3
"""Single-SNP uniform BQ30, no two-site integration."""
import argparse,pathlib,json,subprocess,hashlib,concurrent.futures
import pysam
R=pathlib.Path(__file__).resolve().parents[1];p=argparse.ArgumentParser();p.add_argument('--out',required=True,type=pathlib.Path);p.add_argument('--prepared',required=True,type=pathlib.Path);p.add_argument('--oracle-only',action='store_true');p.add_argument('--reuse',action='store_true');a=p.parse_args();O=a.out.resolve();O.mkdir(parents=True,exist_ok=a.reuse);F=a.prepared.resolve();J=R/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar';pin=json.loads((R/'docs/upstream-lock.json').read_text())['local_jar_sha256'];assert hashlib.sha256(J.read_bytes()).hexdigest()==pin
EX=R/'target/debug/examples/rust_joint_dev';SNP=R/'target/debug/examples/isolated_snp_gvcf_dev';IV='chr1:301-750'
def run(cmd,rust=False):return subprocess.run(list(map(str,cmd)),capture_output=True,text=True,env={'PATH':''} if rust else None,timeout=180)
def ok(cmd,rust=False):
 r=run(cmd,rust);assert r.returncode==0,(cmd,r.stderr[-1500:]);return r.stdout
def rows(p):return [l for l in p.read_text().splitlines() if not l.startswith('#')]
def java(tool,ref,*args):ok(['java','-XX:-UsePerfData','-Xmx512m','-jar',J,tool,'-R',ref,*args])
reports=[];guards=[]
def snap():return {str(p):hashlib.sha256(p.read_bytes()).hexdigest() for p in O.rglob('*') if p.is_file()}
def reject(name,cmd):
 before=snap();r=run(cmd,True);assert r.returncode==2 and not r.stdout and snap()==before,(name,r.returncode,r.stderr);guards.append({'case':name,'error':r.stderr.strip()})
for nc in [1,2]:
 d=O/f'c{nc}';d.mkdir(exist_ok=a.reuse);ref=F/f'n5_c{nc}'/'ref.fa';names=['Z','M','H','D','A'];bams=[d/(n+'.bam') for n in names];original=[d/(n+'.original.g.vcf') for n in names];sources=[d/(n+'.rust.g.vcf') for n in names]
 if not a.reuse:
  for name,bam in zip(names,bams):
   with pysam.AlignmentFile(str(F/f'n5_c{nc}'/(name+'.bam')),'rb') as src,pysam.AlignmentFile(str(bam),'wb',header=src.header) as dst:
    for r in src:r.query_qualities=[30]*r.query_length;dst.write(r)
   pysam.index(str(bam))
  def producer(i):java('HaplotypeCaller',ref,'-I',bams[i],'-L',IV,'-ERC','GVCF','-O',original[i])
  with concurrent.futures.ThreadPoolExecutor(max_workers=2) as pool:list(pool.map(producer,range(5)))
  for key,order in [('forward',list(range(5))),('reverse',list(reversed(range(5))))]:
   m=d/(key+'.original.merge.vcf');java('CombineGVCFs',ref,*[x for i in order for x in ['-V',original[i]]],'-O',m);java('GenotypeGVCFs',ref,'-V',m,'-O',d/(key+'.original.joint.vcf'))
 if a.oracle_only:
  q=run([EX,'bam',ref,d/'initial.vcf',IV,'--contributors',nc,*bams],True);assert q.returncode==2 and not (d/'initial.vcf').exists();reports.append({'contributors':nc,'initial_rejection':q.stderr,'original_final':rows(d/'forward.original.joint.vcf')});print(nc,'original ready; current Rust rejects',flush=True);continue
 sample=[]
 for i in range(5):
  ok([SNP,bams[i],ref,IV,sources[i]] if i<nc else [EX,'reference',ref,bams[i],IV,sources[i]],True)
  assert rows(sources[i])==rows(original[i]),(nc,names[i],rows(sources[i]),rows(original[i]));sample.append({'sample':names[i],'gvcf_rows':rows(sources[i]),'bam_sha256':hashlib.sha256(bams[i].read_bytes()).hexdigest()})
 comparisons=[]
 for key,order in [('forward',list(range(5))),('reverse',list(reversed(range(5))))]:
  for mode,typ in [('merge','merge'),('joint','joint')]:
   out=d/(key+'.rust.'+typ+'.vcf');ok([EX,mode,ref,out,*[sources[i] for i in order]],True);assert rows(out)==rows(d/(key+'.original.'+typ+'.vcf')),(nc,key,typ);comparisons.append({'order':key,'mode':mode,'rows':rows(out)})
 out=d/'direct.vcf';args=[EX,'bam',ref,out,IV,'--contributors',nc,*bams];ok(args,True);assert rows(out)==rows(d/'forward.original.joint.vcf');reject(f'{nc}-existing',args)
 for suf in ['.idx','.tbi','.csi']:
  dest=d/(suf+'.vcf');pathlib.Path(str(dest)+suf).write_text('preserve');reject(f'{nc}{suf}',[EX,'bam',ref,dest,*args[4:]])
 for quality in [19,41,255]:
  bad=d/f'q{quality}.bam'
  with pysam.AlignmentFile(str(bams[-1]),'rb') as src,pysam.AlignmentFile(str(bad),'wb',header=src.header) as dst:
   for r in src:r.query_qualities=[quality]*r.query_length;dst.write(r)
  for existing in [False,True]:
   dest=d/f'q{quality}-{existing}.vcf'
   if existing:dest.write_text('preserve')
   reject(f'{nc}-q{quality}-{existing}',[EX,'bam',ref,dest,IV,'--contributors',nc,*bams[:-1],bad])
 reports.append({'contributors':nc,'samples':sample,'comparisons':comparisons,'direct_rows':rows(out)})
 print(nc,'whole pipeline exact',flush=True)
(O/('initial.json' if a.oracle_only else 'results.json')).write_text(json.dumps({'jar_sha256':pin,'reports':reports,'guards':guards,'uniform_bq':30},indent=2)+'\n')
