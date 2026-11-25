#!/usr/bin/env python3
"""Pinned original compressed full-scan contracts, synthetic source only."""
import argparse,gzip,hashlib,json,pathlib,subprocess
from bam_fixtures import bgzf
R=pathlib.Path(__file__).resolve().parents[1];p=argparse.ArgumentParser();p.add_argument('--out',type=pathlib.Path,required=True);p.add_argument('--source',type=pathlib.Path,required=True);a=p.parse_args();O=a.out.resolve();O.mkdir(parents=True);data=a.source.read_bytes();jar=R/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar';sha=hashlib.sha256(jar.read_bytes()).hexdigest();assert sha==json.loads((R/'docs/upstream-lock.json').read_text())['local_jar_sha256'];J=['java','-XX:-UsePerfData','-Xmx512m','-jar',str(jar)];flags=['-OVI','false','--add-output-vcf-command-line','false'];results=[]
valid=bgzf(data,1000)
for name,raw,index in [('no-index',valid,False),('indexed',valid,True),('bad-index',valid,'bad'),('gzip',gzip.compress(data,mtime=0),False),('gzip-index',gzip.compress(data,mtime=0),'copy'),('crc',valid[:-8]+bytes([valid[-8]^1])+valid[-7:],True),('truncated',valid[:-5],True),('no-eof',valid[:-28],True)]:
 path=O/(name+'.vcf.gz');path.write_bytes(raw)
 if index:
  tmp=O/(name+'-index-source.vcf.gz');tmp.write_bytes(valid);q=subprocess.run(J+['IndexFeatureFile','-I',str(tmp)],capture_output=True,text=True);assert q.returncode==0,q.stderr;pathlib.Path(str(path)+'.tbi').write_bytes(b'bad' if index=='bad' else pathlib.Path(str(tmp)+'.tbi').read_bytes())
 dest=O/(name+'.vcf');q=subprocess.run(J+['SelectVariants','-V',str(path),'-O',str(dest),'-sn','S0000','-sn','S0127',*flags],capture_output=True,text=True);(O/(name+'.log')).write_text(q.stderr);results.append({'case':name,'exit':q.returncode,'output_exists':dest.exists(),'stderr_tail':q.stderr[-1800:]})
(O/'results.json').write_text(json.dumps({'jar_sha256':sha,'source_sha256':hashlib.sha256(data).hexdigest(),'cases':results},indent=2)+'\n');print([(r['case'],r['exit']) for r in results])
