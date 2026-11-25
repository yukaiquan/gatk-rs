#!/usr/bin/env python3
"""Saved-reference component regression only; no new coordinate diagnostics or caller."""
import argparse,hashlib,json,subprocess
from pathlib import Path
R=Path(__file__).resolve().parents[1];p=argparse.ArgumentParser();p.add_argument('--out',required=True,type=Path);a=p.parse_args();O=a.out.resolve();O.mkdir(parents=True,exist_ok=False);B=R/'target/debug/gatkrs';F=R/'tests/work/genotype-indexed-ref-v2'
m=json.loads((R/'docs/genotype-indexed-reference-results.json').read_text());checks=[];guards=[];hashes={}
def rows(p):return [l for l in p.read_text().splitlines() if not l.startswith('#')]
def cmd(ref,merged,out):return list(map(str,[B,'GenotypeGVCFs','--rust-experimental','true','--rust-indexed-reference','true','-R',ref,'-V',merged,'-O',out,'--create-output-variant-index','false']))
def run(c):return subprocess.run(c,env={'PATH':''},capture_output=True,text=True,timeout=30)
for c in m['checks']:
 d=F/f"o{c['offset']}";merged=d/'original-merged.g.vcf';assert hashlib.sha256(merged.read_bytes()).hexdigest()==c['original_merged_sha256']
 for f in [merged,d/'ref.fa',d/'ref.fa.fai',d/'ref.dict']:hashes[str(f)]=hashlib.sha256(f.read_bytes()).hexdigest()
 out=O/f"o{c['offset']}.vcf";q=run(cmd(d/'ref.fa',merged,out));assert q.returncode==0,q.stderr;assert rows(out)==c['exact_final_rows'];checks.append({'offset':c['offset'],'absolute_SNP':c['absolute_SNP'],'unchanged_full_final_rows':True})
for c in m['guards']:
 d=F/c['name'];out=O/'bad.vcf';q=run(cmd(d/'ref.fa',d/'input.g.vcf',out));assert q.returncode!=0 and not out.exists();guards.append(c['name'])
d=F/'o4000';q=run(list(map(str,[B,'CombineGVCFs','--rust-experimental','true','--rust-indexed-reference','true','-R',d/'ref.fa','-V',d/'derived0.g.vcf','-V',d/'derived1.g.vcf','-O',O/'not-enabled.g.vcf','--create-output-variant-index','false'])));assert q.returncode!=0 and 'unsupported CombineGVCFs argument' in q.stderr and not (O/'not-enabled.g.vcf').exists();guards.append('Combine_indexed_entry_not_enabled')
for file,h in hashes.items():assert hashlib.sha256(Path(file).read_bytes()).hexdigest()==h
result={'baseline_provenance':m['oracle'],'scope':'Reuses only saved translated diagnostics to check existing Genotype behavior; not natural long-reference pair evidence','checks':checks,'guards':guards,'unchanged_input_sha256':hashes,'new_BAM_caller_or_gVCF_input':False,'Combine_indexed_entry_enabled':False}
(O/'results.json').write_text(json.dumps(result,indent=2)+'\n');print('PASS',len(checks),'old Genotype rows;',len(guards),'guards; no Combine admission')
