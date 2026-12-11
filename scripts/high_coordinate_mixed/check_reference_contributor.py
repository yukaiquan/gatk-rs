"""Reuse full chain checker, then verify exact-reference dispatch fails closed."""
import argparse,json,subprocess,sys,os
from pathlib import Path
import pysam
p=argparse.ArgumentParser(description=__doc__)
for k in ('fixture','baseline','bin-dir','output'):p.add_argument('--'+k,type=Path,required=True)
a=p.parse_args();w=a.fixture.resolve();b=a.baseline.resolve();bins=a.bin_dir.resolve();o=a.output.resolve()
subprocess.run([sys.executable,str(Path(__file__).with_name('check_rust_chain_v1.py')),'--fixture',str(w),'--baseline',str(b),'--baseline-manifest',str(Path(__file__).with_name('reference-contributor-v1-sha256.json')),'--bin-dir',str(bins),'--output',str(o)],check=True)
with pysam.VariantFile(str(o/'DTH.vcf')) as f:
 r=next(f);s=r.samples['D2'];assert s['GT']==(0,0) and s['AD']==(30,0) and s['DP']==30 and s['GQ']==90 and s['PL']==(0,90,1313)
 assert r.info['AC']==(3,) and r.info['AN']==12 and r.info['AF']==(0.25,)
commands=[]
for mode in ('late-flag','late-quality','truncated'):
 bam=o/(mode+'.bam')
 if mode=='truncated':
  data=(b/'D2.bam').read_bytes();bam.write_bytes(data[:len(data)//2])
 else:
  with pysam.AlignmentFile(str(b/'D2.bam'),'rb') as src:
   records=list(src)
   if mode=='late-flag':records[-1].flag|=512
   else:records[-1].query_qualities=[10]*len(records[-1].query_sequence)
   with pysam.AlignmentFile(str(bam),'wb',header=src.header) as out:
    for r in records:out.write(r)
 target=o/(mode+'.must-not-exist')
 cmd=[str(bins/'check_rust_caller_product_dev'),str(w/'ref.fa'),str(bam),'artificialHigh:900-1400',str(target),'2'];commands.append(cmd)
 q=subprocess.run(cmd,env=os.environ|{'PATH':''},capture_output=True,text=True);assert q.returncode!=0 and not target.exists(),q.stderr
 (o/(mode+'.log')).write_text(q.stderr)
(o/'reference-negative-commands.json').write_text(json.dumps(commands,indent=2)+'\n')
r={'reference_caller_exact_rows':20,'variant_callers_exact_rows':44,'reference_call':{'GT':'0/0','AD':[30,0],'DP':30,'GQ':90,'PL':[0,90,1313]},'AC':3,'AN':12,'AF':0.25,'reference_dispatch_negatives':['late unsupported flag','late low quality','truncated BAM']}
(o/'reference-results.json').write_text(json.dumps(r,indent=2)+'\n');print(json.dumps(r))
