#!/usr/bin/env python3
"""Pinned original compressed-input probe; compresses approved saved gVCFs only."""
import argparse,gzip,hashlib,json,subprocess
from pathlib import Path
from bam_fixtures import bgzf
R=Path(__file__).resolve().parents[1];p=argparse.ArgumentParser();p.add_argument('--out',type=Path,required=True);a=p.parse_args();O=a.out.resolve();O.mkdir(parents=True,exist_ok=False)
m=json.loads((R/'docs/original-rust-pair-baseline.json').read_text());jar=R/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar';assert hashlib.sha256(jar.read_bytes()).hexdigest()==m['jar_sha256']
J=['java','-XX:-UsePerfData','-Xmx512m','-jar',str(jar)];ref=R/'tests/work/nonref-likelihoods/balanced24/ref.fa';s=R/'tests/work/isolated-snp-gvcf-v1/balanced24/original.g.vcf';b=R/'tests/work/reference-only-bam/depth1q20/GVCF.vcf';g=R/'tests/work/original-rust-pair-baseline/depth1q20-SR/merged.g.vcf'
def rows(p):return [l for l in p.read_text().splitlines() if not l.startswith('#')]
results=[]
for tool,src,expected in [('CombineGVCFs',s,m['cases'][0]['merged_rows']),('GenotypeGVCFs',g,m['cases'][0]['final_rows'])]:
 for mode in ['unindexed','indexed','bad-index','gzip','alternate-suffix']:
  d=O/(tool+'-'+mode);d.mkdir();v=d/('input.gvcf.gz' if mode=='alternate-suffix' else 'input.g.vcf.gz');data=src.read_bytes();v.write_bytes(gzip.compress(data,mtime=0) if mode=='gzip' else bgzf(data,1000))
  if mode=='indexed':
   q=subprocess.run(J+['IndexFeatureFile','-I',str(v)],capture_output=True,text=True);assert q.returncode==0,q.stderr
  if mode=='bad-index':Path(str(v)+'.tbi').write_bytes(b'bad')
  out=d/'out.vcf';c=J+[tool,'-R',str(ref),'-V',str(v),'-O',str(out),'--create-output-variant-index','false']
  if tool=='CombineGVCFs':c+=['-V',str(b)]
  q=subprocess.run(c,capture_output=True,text=True);(d/'stderr.log').write_text(q.stderr)
  equal=q.returncode==0 and rows(out)==expected
  if q.returncode==0:assert equal,(tool,mode)
  results.append({'tool':tool,'mode':mode,'exit':q.returncode,'exact_rows':equal,'source_sha256':hashlib.sha256(data).hexdigest(),'stderr_tail':q.stderr[-1000:]})
(O/'results.json').write_text(json.dumps({'jar_sha256':m['jar_sha256'],'cases':results},indent=2)+'\n');print([(c['tool'],c['mode'],c['exit']) for c in results])
