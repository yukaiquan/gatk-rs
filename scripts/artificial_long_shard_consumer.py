#!/usr/bin/env python3
"""Pinned original Genotype reads Rust's artificial merged files, no Caller."""
from pathlib import Path
import argparse,json,subprocess,hashlib
p=argparse.ArgumentParser();p.add_argument('--oracle',type=Path,required=True);p.add_argument('--rust',type=Path,required=True);a=p.parse_args();R=Path(__file__).resolve().parents[1];D=a.oracle.resolve();O=a.rust.resolve();out=O/'original-consumer';out.mkdir();gold=json.loads((D/'results.json').read_text());J=R/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar';assert hashlib.sha256(J.read_bytes()).hexdigest()==gold['jar_sha256'];checks=[]
for c in gold['cases']:
 name=c['contig']+'-'+c['order'];dest=out/(name+'.vcf');cmd=['java','-XX:-UsePerfData','-Xmx512m','-jar',str(J),'GenotypeGVCFs','-R',str(D/'ref.fa'),'-V',str(O/(name+'.merged.g.vcf')),'-O',str(dest),'--create-output-variant-index','false'];q=subprocess.run(cmd,capture_output=True,text=True,timeout=120);assert q.returncode==0,q.stderr[-4000:];rows=[l for l in dest.read_text().splitlines() if not l.startswith('#')];assert rows==c['final_rows'];checks.append({'case':name,'argv':cmd,'final_rows':rows})
(out/'results.json').write_text(json.dumps(checks,indent=2)+'\n');print('PASS',len(checks),'original Genotype reads of Rust merged files')
