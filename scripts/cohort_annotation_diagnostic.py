#!/usr/bin/env python3
"""Positive-depth artificial single-SNP annotation oracle; no native admission."""
import argparse, ast, hashlib, json, pathlib, subprocess
R=pathlib.Path(__file__).resolve().parents[1]
p=argparse.ArgumentParser();p.add_argument('--out',type=pathlib.Path,required=True);p.add_argument('--unaligned',action='store_true');a=p.parse_args();O=a.out.resolve();O.mkdir(parents=True,exist_ok=False)
J=R/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar'
assert hashlib.sha256(J.read_bytes()).hexdigest()=='882e180707e0e6887885853fc486fa54098620fe9a80bdcdaaa655c7e3861365'
def run(cmd):
 q=subprocess.run(list(map(str,cmd)),capture_output=True,text=True,timeout=180)
 assert q.returncode==0,q.stderr[-4000:]
 return q.stdout
seq='ACGT'*25;ref=O/'toy.fa';ref.write_text('>toy\n'+seq+'\n');(O/'toy.fa.fai').write_text('toy\t100\t5\t100\t101\n');(O/'toy.dict').write_text('@HD\tVN:1.6\n@SQ\tSN:toy\tLN:100\tM5:'+hashlib.md5(seq.encode()).hexdigest()+'\n')
tree=ast.parse((R/'scripts/cohort_scale_diagnostic.py').read_text())
base=next(n.value.value for n in tree.body if isinstance(n,ast.Assign) and any(isinstance(t,ast.Name) and t.id=='header' for t in n.targets))
extra=''.join('##INFO=<ID='+k+',Number=1,Type=Float,Description="Artificial rank statistic">\n' for k in ['BaseQRankSum','MQRankSum','ReadPosRankSum'])+'##INFO=<ID=RAW_MQandDP,Number=2,Type=Integer,Description="Raw MQ and depth">\n##FORMAT=<ID=SB,Number=4,Type=Integer,Description="Strand counts">\n'
rows=lambda x:[l for l in x.read_text().splitlines() if not l.startswith('#')]
cases=[]
for n,k in [(6,1),(6,3),(12,1),(12,6)]:
 d=O/f'n{n}-k{k}';d.mkdir();inputs=[];values=[]
 for i in range(n):
  # Deliberately nonmonotonic values expose first-value and mean-of-two bugs.
  v=[4.125,-1.275,2.375,0.125,3.125,1.375][i%6];dp=20+i*2;variant=i<k
  lines=[base+extra+'#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t'+f'S{i:02}']
  lines.append(f'toy\t1\t.\tA\t<NON_REF>\t.\t.\tEND=48\tGT:DP:GQ:MIN_DP:PL\t0/0:{dp}:60:{dp}:0,60,600')
  if variant:
   values.append(v);sb=[dp//2-2,2,3,dp//2-3]
   info=f'DP={dp};RAW_MQandDP={2500*dp},{dp};BaseQRankSum={v};MQRankSum={v+1};ReadPosRankSum={v-1}'
   lines.append(f'toy\t49\t.\tA\tC,<NON_REF>\t80\t.\t{info}\tGT:AD:DP:GQ:PL:SB\t0/1:{dp//2},{dp//2},0:{dp}:80:80,0,80,100,100,160:'+','.join(map(str,sb)))
  else:lines.append(f'toy\t49\t.\tA\t<NON_REF>\t.\t.\tEND=49\tGT:DP:GQ:MIN_DP:PL\t0/0:{dp}:60:{dp}:0,60,600')
  lines.append(f'toy\t50\t.\tC\t<NON_REF>\t.\t.\tEND=100\tGT:DP:GQ:MIN_DP:PL\t0/0:{dp}:60:{dp}:0,60,600')
  if a.unaligned:
   headerline=lines[0];snp=lines[2] if variant else None
   intervals=([(1,20+i),(21+i,48),(50,70+i),(71+i,100)] if variant else [(1,30+i),(31+i,60+i),(61+i,100)])
   blocks=[]
   for start,end in intervals:
    bd=dp if start<=49<=end else dp+2
    bg=60+(start%3)
    blocks.append((start,f'toy\t{start}\t.\t{seq[start-1]}\t<NON_REF>\t.\t.\tEND={end}\tGT:DP:GQ:MIN_DP:PL\t0/0:{bd}:{bg}:{bd}:0,{bg},{10*bg}'))
   if snp:blocks.append((49,snp))
   lines=[headerline]+[line for _,line in sorted(blocks)]
  x=d/f'S{i:02}.g.vcf';x.write_text('\n'.join(lines)+'\n');inputs.append(x)
 prior=None
 for label,order in [('forward',inputs),('reverse',inputs[::-1])]:
  m=d/(label+'.merged.g.vcf');f=d/(label+'.final.vcf')
  run(['java','-XX:-UsePerfData','-Xmx512m','-jar',J,'CombineGVCFs','-R',ref,*sum([['-V',x] for x in order],[]),'-O',m,'--create-output-variant-index','false'])
  run(['java','-XX:-UsePerfData','-Xmx512m','-jar',J,'GenotypeGVCFs','-R',ref,'-V',m,'-O',f,'--create-output-variant-index','false'])
  mr,fr=rows(m),rows(f)
  assert len(mr)>=3 and len(fr)==1
  if prior is not None:assert prior==(mr,fr)
  prior=mr,fr
  cases.append(dict(samples=n,contributors=k,order=label,values=values,merged_rows=mr,final_rows=fr,input_hashes={x.name:hashlib.sha256(x.read_bytes()).hexdigest() for x in inputs}))
(O/'results.json').write_text(json.dumps(dict(scope='Artificial positive-depth single SNP original-command evidence; not Rust full-line equivalence or native producer admission',cases=cases),indent=2)+'\n')
print('verified',len(cases),'original merge/final pairs')
