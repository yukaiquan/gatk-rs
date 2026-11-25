#!/usr/bin/env python3
"""Read-only natural-pair census over approved saved artifacts. Never merges inputs."""
from pathlib import Path
import hashlib,json
R=Path(__file__).resolve().parents[1]
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def rows(p):return [x for x in p.read_text().splitlines() if not x.startswith('#')]
def extent(data):
 f=data[0].split('\t');l=data[-1].split('\t');return [f[0],int(f[1]),int(l[7].split('END=')[1])]
def inspect(path,template):
 lines=path.read_text().splitlines();metadata={l for l in lines if l.startswith('##') and not l.startswith('##contig=')}
 assert metadata==set((R/template).read_text().splitlines()),path
 header=next(l for l in lines if l.startswith('#CHROM')).split('\t');assert len(header)==10
 return {'path':str(path.relative_to(R)),'sha256':sha(path),'sample':header[9],'extent':extent(rows(path))}
snps=[];refs=[]
for c in json.loads((R/'docs/isolated-snp-gvcf-results.json').read_text())['native']:
 for p,h in c['input_hashes'].items():assert sha(Path(p))==h
 path=R/'tests/work/haplotype-cli-final'/(c['case']+'.g.vcf');data=rows(path);assert data==c['original_gvcf_rows']
 info=inspect(path,'native-gvcf-oracle/rust-snp-schema.txt');info.update(case=c['case'],reference_sha256=next(h for p,h in c['input_hashes'].items() if p.endswith('.fa')))
 variants=[l for l in data if l.split('\t')[4]!='<NON_REF>'];assert len(variants)==1
 info['variant_row']=variants[0];snps.append(info)
for c in json.loads((R/'docs/reference-only-bam-results.json').read_text())['comparisons']:
 if c['mode']!='blocks':continue
 for p,h in c['input_hashes'].items():assert sha(R/'tests/work/ref-confidence-native-v2'/c['case']/p)==h
 path=R/'tests/work/hc-reference-final'/(c['case']+'.g.vcf');data=rows(path);assert data==c['rows']
 info=inspect(path,'native-gvcf-oracle/rust-reference-schema.txt');info.update(case=c['case'],reference_sha256=c['input_hashes']['ref.fa']);refs.append(info)
pairs=[]
for s in snps:
 for r in refs:
  if s['reference_sha256']!=r['reference_sha256'] or s['extent']!=r['extent']:continue
  assert s['sample']!=r['sample']
  pos=int(s['variant_row'].split('\t')[1]);cover=[]
  for line in rows(R/r['path']):
   f=line.split('\t');end=int(f[7].split('END=')[1])
   if int(f[1])<=pos<=end:cover.append(line)
  assert len(cover)==1
  pairs.append({'snp_case':s['case'],'reference_case':r['case'],'samples':[s['sample'],r['sample']], 'reference_sha256':s['reference_sha256'],'extent':s['extent'],'reference_record_covering_snp':cover[0], 'combined_oracle_available_in_reviewed_roots':False})
search=[]
for folder in ['core-tail-final','isolated-snp-gvcf-v1','reference-only-bam','caller-joint-edge']:
 hits=[];count=0
 for p in (R/'tests/work'/folder).rglob('*.vcf'):
  if not p.is_file() or p.is_symlink():continue
  count+=1
  with p.open(errors='replace') as f:
   for line in f:
    if line.startswith('#CHROM'):
     samples=line.strip().split('\t')[9:]
     if len(samples)==2 and set(samples)=={'sample','REF'}:hits.append(str(p.relative_to(R)))
     break
  # No data records are changed or synthesized.
 search.append({'root':'tests/work/'+folder,'vcf_files_examined':count,'matching_two_sample_headers':hits})
assert len(pairs)==90 and not any(s['matching_two_sample_headers'] for s in search)
files=['src/combine_gvcfs.rs','src/genotype_gvcfs.rs','examples/native_combine_gvcfs_dev.rs','native-gvcf-oracle/rust_schema.rs','native-gvcf-oracle/merged_input.rs']
print(json.dumps({'scope':'Read-only same-reference/same-interval census, not merging or inference acceptance','snp_producers':snps,'reference_producers':refs,'natural_pairs':pairs,'baseline_search':search,'source_hashes':{p:sha(R/p) for p in files},'runtime_changes':False,'new_inputs':False,'blocker':'No independent original two-sample merged/final baseline for the natural sample/REF pairs in the reviewed saved roots; current merged Rust reader also requires original-derived provenance/schema.'},indent=2))
