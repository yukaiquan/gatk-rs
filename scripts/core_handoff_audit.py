#!/usr/bin/env python3
"""Read-only saved-artifact/contract audit; no callers, writes, BAM creation or Java.
Print JSON to stdout. Missing approved fixtures fail, never regenerate them.
"""
from pathlib import Path
import hashlib,json
R=Path(__file__).resolve().parents[1]
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def rows(p):return [l for l in p.read_text().splitlines() if not l.startswith('#')]
def summary(p):
 text=p.read_text();data=rows(p)
 return {'sha256':sha(p),'rows':len(data),'sources':[l for l in text.splitlines() if l.startswith('##source=')],
         'formats':sorted({l.split('\t')[8] for l in data}),
         'samples':next(l.split('\t')[9:] for l in text.splitlines() if l.startswith('#CHROM'))}
results={'mode':'read-only saved artifacts, no new execution or biological input','reference':[],'snp':[],'merged':[]}
ref_manifest=json.loads((R/'docs/reference-only-bam-results.json').read_text())
for c in ref_manifest['comparisons']:
 if c['mode']!='blocks':continue
 d=R/'tests/work/reference-only-bam'/c['case']
 for name,h in c['input_hashes'].items():assert sha(R/'tests/work/ref-confidence-native-v2'/c['case']/name)==h
 original=d/'GVCF.vcf';rust=d/'blocks.vcf'
 assert rows(original)==rows(rust)==c['rows']
 assert all(l.split('\t')[4]=='<NON_REF>' for l in rows(rust))
 results['reference'].append({'case':c['case'],'complete_rows_exact':True,'original':summary(original),'rust':summary(rust)})
snp=json.loads((R/'docs/isolated-snp-gvcf-results.json').read_text())
for c in snp['native']:
 for path,h in c['input_hashes'].items():assert sha(Path(path))==h
 rust=R/'tests/work/haplotype-cli-final'/(c['case']+'.g.vcf')
 assert rows(rust)==c['original_gvcf_rows']
 results['snp'].append({'case':c['case'],'complete_rows_exact':True,'rust':summary(rust)})
core=json.loads((R/'docs/core-gvcf-acceptance.json').read_text())
for c in core['cases']:
 for order in c['orders']:
  label=''.join(map(str,order['order']));d=R/'tests/work/core-tail-final'/c['case']/('order'+label)
  for producer in ['original','rust']:
   path=d/(producer+'.g.vcf');assert sha(path)==order['merge'][producer+'_sha256'];assert rows(path)==order['original_merged_rows']
  results['merged'].append({'case':c['case'],'order':label,'complete_rows_exact':True,'original':summary(d/'original.g.vcf'),'rust':summary(d/'rust.g.vcf'),'frozen_final_rows':order['original_final_rows']})
files=['src/haplotype_caller.rs','src/combine_gvcfs.rs','src/genotype_gvcfs.rs','src/reference_confidence_bam.rs','examples/reference_only_bam_dev.rs','examples/native_combine_gvcfs_dev.rs','native-gvcf-oracle/rust_schema.rs','native-gvcf-oracle/schema.rs','native-gvcf-oracle/merged_input.rs','native-gvcf-oracle/block.rs']
results['contract_source_sha256']={f:sha(R/f) for f in files}
results['conclusions']={'public_haplotype_to_public_combine':False,'original_producers_to_public_combine_to_public_genotype':'verified narrow single-SNP intersection; see installed CLI evidence','rust_reference_component_to_public_combine':False,'internal_rust_merger':'3–5 samples, not a two-sample replacement','reference_only_public_entry':'not provided by current HaplotypeCaller','runtime_changes':False}
print(json.dumps(results,indent=2))
