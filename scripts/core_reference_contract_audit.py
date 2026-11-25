#!/usr/bin/env python3
"""Read-only core reference-contract audit. No FASTA/BAM/gVCF generation or CLI admission."""
import argparse,hashlib,json,subprocess
from pathlib import Path
R=Path(__file__).resolve().parents[1];p=argparse.ArgumentParser();p.add_argument('--out',required=True,type=Path);a=p.parse_args()
checks=[
 ('core whole-file reference read','src/combine_gvcfs.rs','let reference = native::read_small(Path::new(reference))?;'),
 ('genotype whole-file reference read','src/genotype_gvcfs.rs','let reference = read_small(Path::new(reference))?;'),
 ('whole-file 1 MiB budget','examples/combine_gvcfs_dev.rs','file.take(LIMIT + 1).read_to_end(&mut text)?;'),
 ('whole-reference sequence allocation','examples/native_combine_gvcfs_dev.rs','let bases: Vec<_> = sequence.lines().flat_map(str::bytes).collect();'),
 ('merge original/Rust reference caps','examples/native_combine_gvcfs_dev.rs','bases.len() > if rust { 2000 } else { 4096 }'),
 ('merge exact declared contig length','examples/native_combine_gvcfs_dev.rs','schema::validate(s, contig, bases.len())'),
 ('merge REF absolute indexing','examples/native_combine_gvcfs_dev.rs','bases.get(pos as usize - 1..pos as usize - 1 + f[3].len())'),
 ('new reference-row absolute base','examples/native_combine_gvcfs_dev.rs','(bases[pos as usize - 1] as char).to_string()'),
 ('genotype independent 8192 byte cap','native-gvcf-oracle/merged_input.rs','reference.len() > 8192'),
 ('genotype common scalar 1 million cap','native-gvcf-oracle/merged_input.rs','if n > 1_000_000'),
 ('POS uses common scalar parser','native-gvcf-oracle/merged_input.rs','let pos = number(f[1])?;'),
 ('genotype REF absolute indexing','native-gvcf-oracle/merged_input.rs','bases.as_bytes().get(pos as usize - 1)'),
 ('genotype END uses full contig length','native-gvcf-oracle/merged_input.rs','if end as usize > bases.len()'),
 ('reference FAI contig length cap','src/reference.rs','e.length > i32::MAX as u64'),
 ('reference dictionary/FAI consistency','src/reference.rs','dictionary and FAI disagree'),
 ('reference full scan at open','src/reference.rs',".read_until(b'\\n', &mut line)"),
 ('optional M5 checked after full contig','src/reference.rs','reference dictionary M5 mismatch'),
 ('FAI offset checked during full scan','src/reference.rs','FAI sequence offset differs from FASTA'),
 ('reference fetch query cap','src/reference.rs','end - start >= 64 * 1024 * 1024'),
 ('reference fetch absolute seek','src/reference.rs','.seek(SeekFrom::Start(offset))'),
]
findings=[]
for label,path,needle in checks:
 raw=(R/path).read_bytes();lines=raw.decode().splitlines();hits=[{'line':i+1,'text':line.strip()} for i,line in enumerate(lines) if needle in line];assert hits,(label,path)
 findings.append({'finding':label,'path':path,'sha256':hashlib.sha256(raw).hexdigest(),'evidence':hits})
# Existing evidence must not be reinterpreted as a large-reference acceptance.
m=json.loads((R/'docs/original-rust-pair-baseline.json').read_text());ref=R/'tests/work/nonref-likelihoods/balanced24/ref.fa';assert hashlib.sha256(ref.read_bytes()).hexdigest()==m['input_sha256'][str(ref)]
seq=''.join(ref.read_text().splitlines()[1:]);assert len(seq)==1600
report={'mode':'read-only source/manifest audit; no caller, new input, algorithm or CLI change','local_commit':subprocess.check_output(['git','rev-parse','HEAD'],cwd=R,text=True).strip(),'remote_baseline':'f427d8cb07bf049250867f3cb576a22dbae1268f','findings':findings,'existing_oracle_reference_bases':len(seq),'existing_oracle_single_SNP_positions':sorted({int(row.split('\t')[1]) for c in m['cases'] for row in c['final_rows']}),'not_verified':['long FASTA core input','bounded reference-only range reads without full scan','absolute high-position REF/END access','wrong FAI/dictionary handling in a new core mode','full reference identity from partial reads'],'decision':'Do not expose indexed core reference mode until coordinate-aware accessor and identity contract are independently verified.'}
a.out.parent.mkdir(parents=True,exist_ok=True)
with a.out.open('x') as f:json.dump(report,f,indent=2);f.write('\n')
print('PASS',len(findings),'source checks; existing oracle reference',len(seq),'bases; indexed core mode not enabled')
