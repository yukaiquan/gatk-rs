"""Compare independently computed conditional Rust fields with Broad final calls."""
import argparse,json,subprocess
from pathlib import Path
import pysam
p=argparse.ArgumentParser(description=__doc__);p.add_argument('--workdir',type=Path,required=True);p.add_argument('--checker',type=Path,required=True);p.add_argument('--output',type=Path,required=True);a=p.parse_args()
w=a.workdir.resolve();out=a.output.resolve();out.mkdir(exist_ok=False)
merged=[w/'audit'/f'{s}-{o}.g.vcf' for s in ('first','second') for o in ('ABC','CBA')]
cmd=[str(a.checker.resolve()),str(w/'fixture/ref.fa'),'artificialHigh','1145','1190',*map(str,merged)]
# The calculation subprocess receives ONLY merged files, never final oracle files.
q=subprocess.run(cmd,capture_output=True,text=True);assert q.returncode==0,q.stderr
(out/'rust.tsv').write_text(q.stdout)
expected=[]
for path in merged:
 final=path.with_name(path.name.replace('.g.vcf','.vcf'))
 with pysam.VariantFile(str(final)) as f:
  for r in f:
   for name,s in r.samples.items():
    gt='/'.join('.' if v is None else str(v) for v in s['GT']);gq=s.get('GQ');pl=s.get('PL')
    expected.append('\t'.join([path.name,str(r.pos),name,gt,'.' if gq is None else str(gq),'.' if pl is None or all(v is None for v in pl) else ','.join(map(str,pl)),','.join(map(str,r.info['AC'])),str(r.info['AN'])]))
actual=q.stdout.splitlines();assert len(actual)==len(expected)
diffs=[{'rust':x,'broad':y} for x,y in zip(actual,expected) if x!=y]
report={'comparisons':len(expected),'records':8,'fields':['GT','GQ','PL','AC','AN'],'tolerance':'exact integer/index/missing equality','differences':diffs,'conditional_retention':'all existing ALT except NON_REF; NOT an AF selection result','unverified':['QUAL','MLEAC','MLEAF','AF posterior','automatic ALT retention','other INFO','AD','complete final VCF']}
# A valid-width covered tie is explicitly outside the conditional model.
lines=merged[0].read_text().splitlines()
for i,line in enumerate(lines):
 if line.startswith('#'):continue
 f=line.split('\t')
 if f[4]=='<NON_REF>':continue
 keys=f[8].split(':');v=f[9].split(':');pl=list(map(int,v[keys.index('PL')].split(',')))
 best=min(range(len(pl)),key=pl.__getitem__);other=0 if best!=0 else 1;pl[other]=pl[best]
 v[keys.index('PL')]=','.join(map(str,pl));f[9]=':'.join(v);lines[i]='\t'.join(f);break
bad=out/'covered-tie.g.vcf';bad.write_text('\n'.join(lines)+'\n')
t=subprocess.run(cmd[:5]+[str(merged[1]),str(bad)],capture_output=True,text=True)
assert t.returncode!=0 and not t.stdout and 'covered tied PL not validated' in t.stderr,t
report['covered_tie_rejection']={'exit':t.returncode,'error':t.stderr.strip(),'partial_report':False}
(out/'results.json').write_text(json.dumps(report,indent=2)+'\n');print(json.dumps(report,indent=2));assert not diffs
