"""Actual BAM no-coverage vs reference evidence through the bounded Rust chain."""
import argparse,json,subprocess,sys
from pathlib import Path
import pysam
p=argparse.ArgumentParser(description=__doc__)
for k in ('fixture','baseline','bin-dir','output'):p.add_argument('--'+k,type=Path,required=True)
a=p.parse_args();b=a.baseline.resolve();o=a.output.resolve()
with pysam.AlignmentFile(str(b/'D2.bam'),'rb') as f:
 reads=list(f);assert len(reads)==30
 assert all(r.reference_end<=1168 or r.reference_start>=1169 for r in reads)
 assert any(r.reference_start<1400 and r.reference_end>900 for r in reads)
subprocess.run([sys.executable,str(Path(__file__).with_name('check_rust_chain_v1.py')),'--fixture',str(a.fixture.resolve()),'--baseline',str(b),'--baseline-manifest',str(Path(__file__).with_name('uncovered-contributor-v1-sha256.json')),'--bin-dir',str(a.bin_dir.resolve()),'--output',str(o)],check=True)
for label in ('DTH','HTD'):
 with pysam.VariantFile(str(o/(label+'.g.vcf'))) as f:
  r=next(r for r in f if r.pos==1169);s=r.samples['D2'];assert s['GT']==(None,None) and s['DP']==0 and s['PL']==(0,)*6
 with pysam.VariantFile(str(o/(label+'.vcf'))) as f:
  r=next(f);s=r.samples['D2'];assert s['GT']==(None,None)
  for k in ('AD','DP','GQ','PL'):assert s.get(k) is None or all(v is None for v in s[k]),(k,s[k])
  assert r.info['AN']==10 and r.info['AC']==(3,) and abs(r.info['AF'][0]-.3)<1e-6
  assert 'ExcessHet' not in r.info
r={'read_count':30,'reads_at_SNP':0,'merged_DP':0,'merged_PL':[0]*6,'final_GT':'./.','final_AD_DP_GQ_PL':'missing','AN':10,'AC':3,'AF':0.3,'ExcessHet':'absent','default_CLI_changed':False}
(o/'uncovered-results.json').write_text(json.dumps(r,indent=2)+'\n');print(json.dumps(r))
