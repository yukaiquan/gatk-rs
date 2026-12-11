"""Offline block-parser regression; existing artificial Broad files only."""
import argparse, collections, json, subprocess
from pathlib import Path
import pysam
p=argparse.ArgumentParser(description=__doc__)
p.add_argument('--workdir',type=Path,required=True)
p.add_argument('--checker',type=Path,required=True)
p.add_argument('--output',type=Path,required=True)
a=p.parse_args();w=a.workdir.resolve();out=a.output.resolve();out.mkdir(exist_ok=False)
paths=[w/'audit'/f'{s}-{o}.g.vcf' for s in ('first','second') for o in ('ABC','CBA')]
base=[str(a.checker.resolve()),str(w/'fixture/ref.fa'),'artificialHigh','1145','1190']
q=subprocess.run(base+list(map(str,paths)),capture_output=True,text=True);assert q.returncode==0,q.stderr
(out/'parsed.tsv').write_text(q.stdout);(out/'audit.log').write_text(q.stderr)
expected=[];counts=collections.Counter()
vec=lambda x:'.' if x is None or all(v is None for v in x) else ','.join(map(str,x))
for path in paths:
 with pysam.VariantFile(str(path)) as f:
  for r in f:
   # HTSlib stop includes REF span for variants, whereas traversal END is POS.
   kind='ReferenceBlock' if r.alts==('<NON_REF>',) else 'DeletionShadow' if r.alts==('*','<NON_REF>') else 'Variant'
   for name,s in r.samples.items():
    ad=s.get('AD');pl=s.get('PL');dp=s['DP'];m=s.get('MIN_DP');gq=s['GQ']
    evidence='Uncovered' if dp==0 else 'Reference' if ad is None or all(v is None for v in ad) else 'Allelic'
    row=[path.name,str(r.pos),str(r.stop if kind=='ReferenceBlock' else r.pos),name,kind,evidence,str(len(s['GT'])),str(dp),'.' if m is None else str(m),str(gq),vec(ad),vec(pl)]
    expected.append('\t'.join(row));counts[kind+'/'+evidence]+=1
assert q.stdout.splitlines()==expected
lines=paths[0].read_text().splitlines();data=[i for i,l in enumerate(lines) if not l.startswith('#')]
negatives=[]
for label in ['end-gap','end-overlap','end-outside','missing-anchor','missing-shadow','late-ploidy','uncovered-nonzero-pl','missing-min-dp','late-order','late-pl-truncation']:
 x=lines.copy()
 if label.startswith('end-'):
  i=data[0];f=x[i].split('\t');stop={'end-gap':1166,'end-overlap':1168,'end-outside':1191}[label];f[7]=f'END={stop}';x[i]='\t'.join(f)
 elif label=='missing-anchor':
  f=x[data[0]].split('\t');f[7]='END=1168';x[data[0]]='\t'.join(f);del x[data[1]]
 elif label=='missing-shadow':
  i=data[3];f=x[i].split('\t');f[4]='A,<NON_REF>';x[i]='\t'.join(f)
 elif label=='late-order':x[data[-1]],x[data[-2]]=x[data[-2]],x[data[-1]]
 else:
  i=data[-1];f=x[i].split('\t');keys=f[8].split(':');col=11 if label=='uncovered-nonzero-pl' else 9;v=f[col].split(':')
  if label=='late-ploidy':v[0]='./.';v[keys.index('PL')]='0,24,1313'
  elif label=='missing-min-dp':v[keys.index('MIN_DP')]='.'
  elif label=='late-pl-truncation':v[keys.index('PL')]=','.join(v[keys.index('PL')].split(',')[:-1])
  else:v[keys.index('PL')]='1,0,0,0,0'
  f[col]=':'.join(v);x[i]='\t'.join(f)
 dest=out/(label+'.g.vcf');dest.write_text('\n'.join(x)+'\n')
 # A prior good file must not yield a partial success report when this file fails.
 q=subprocess.run(base+[str(paths[1]),str(dest)],capture_output=True,text=True)
 assert q.returncode!=0 and not q.stdout,(label,q.stdout,q.stderr)
 negatives.append({'case':label,'exit':q.returncode,'error':q.stderr.strip()})
report={'files':4,'records':24,'sample_comparisons':len(expected),'field_comparisons':len(expected)*12,'states':dict(counts),'negative_cases':negatives,'scope':'block parser only; no AF or final genotype output'}
(out/'results.json').write_text(json.dumps(report,indent=2)+'\n');print(json.dumps(report,indent=2))
