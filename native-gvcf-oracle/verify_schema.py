#!/usr/bin/env python3
"""Use frozen unchanged producer inputs; do not repeat block or Java oracle work."""
import argparse,hashlib,json,pathlib,subprocess
R=pathlib.Path(__file__).resolve().parents[1]
p=argparse.ArgumentParser();p.add_argument('--fixture',type=pathlib.Path,default=R/'tests/work/native-gvcf-reproduced');p.add_argument('--out',required=True,type=pathlib.Path);a=p.parse_args()
D=a.fixture.resolve();O=a.out.resolve();O.mkdir(parents=True,exist_ok=False)
EX=R/'target/debug/examples/native_gvcf_schema_dev'
expected=json.loads((R/'native-gvcf-oracle/verification.json').read_text())['input_and_oracle_hashes']
paths=[D/'A.g.vcf',D/'B.g.vcf']
before={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in paths}
assert all(expected[n]==v for n,v in before.items()),'fixture differs from frozen native evidence'
def check(left,right):
 r=subprocess.run([EX,D/'ref.fa',left,right],capture_output=True,text=True,timeout=10,env={'PATH':''})
 assert r.returncode==2 and not r.stdout,r
 return r.stderr.strip()
observed=check(*paths)
assert 'producer schema validated for A and B' in observed,observed
for word in ['65 default bands each','chr1:451','QUAL=457.64','SB','465,0,465','whole-file merge NOT admitted']:
 assert word in observed,(word,observed)
a_text,b_text=[p.read_text() for p in paths]
command=next(l for l in a_text.splitlines() if l.startswith('##GATKCommandLine='))
filter_line=next(l for l in a_text.splitlines() if l.startswith('##FILTER='))
band=next(l for l in a_text.splitlines() if l.startswith('##GVCFBlock'))
mutations={
 'missing_lowqual':a_text.replace(filter_line+'\n',''),
 'duplicate_lowqual':a_text.replace(filter_line,filter_line+'\n'+filter_line),
 'wrong_description':a_text.replace('Description="Low quality"','Description="unknown"'),
 'wrong_format_type':a_text.replace('ID=SB,Number=4,Type=Integer','ID=SB,Number=4,Type=Float'),
 'unknown_info':a_text.replace('##source=HaplotypeCaller','##INFO=<ID=X,Number=1,Type=Integer,Description="x">\n##source=HaplotypeCaller'),
 'missing_band':a_text.replace(band+'\n',''),
 'wrong_band_boundary':a_text.replace('maxGQ=1(exclusive)','maxGQ=2(exclusive)',1),
 'duplicate_band':a_text.replace(band,band+'\n'+band),
 'wrong_version':a_text.replace('Version="4.7.0.0"','Version="4.6.0.0"'),
 'unclosed_command':a_text.replace(command,command[:-2]+'>'),
 'inner_quote':a_text.replace('Date="','Date="bad"middle"'),
 'missing_command':a_text.replace(command+'\n',''),
 'duplicate_command':a_text.replace(command,command+'\n'+command.replace('Date="','Date="later ')),
 'wrong_contig_length':a_text.replace('ID=chr1,length=900','ID=chr1,length=901'),
 'extra_sample':a_text.replace('\tFORMAT\tA\n','\tFORMAT\tA\tC\n'),
 'wrong_source':a_text.replace('##source=HaplotypeCaller','##source=CombineGVCFs'),
 'wrong_fileformat':a_text.replace('VCFv4.2','VCFv4.3'),
}
errors={}
for label,text in mutations.items():
 f=O/(label+'.g.vcf');f.write_text(text);err=check(f,paths[1]);assert 'producer schema validated' not in err,(label,err);errors[label]=err
# Only tests copies are changed. Header declaration order and quoted commas are
# not semantic differences; both preserve the native body's explicit refusal.
lines=a_text.splitlines();head=[l for l in lines if l.startswith('##')];rest=[l for l in lines if not l.startswith('##')]
reordered=O/'reordered.g.vcf';reordered.write_text('\n'.join([head[0],*reversed(head[1:]),*rest])+'\n')
assert 'producer schema validated' in check(reordered,paths[1])
quoted=O/'quoted.g.vcf';quoted.write_text(a_text.replace('Date="','Date="synthetic, '))
assert 'producer schema validated' in check(quoted,paths[1])
duplicate=O/'duplicate-sample.g.vcf';duplicate.write_text(b_text.replace('\tFORMAT\tB\n','\tFORMAT\tA\n'))
assert 'duplicate sample name' in check(paths[0],duplicate)
assert before=={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in paths}
report=dict(synthetic_only=True,unchanged_producer_sha256=before,original_diagnostic=observed,invalid_headers_rejected=errors,invariance_checks=['metadata order','comma inside quoted provenance'],duplicate_sample_rejected=True,merge_admitted=False,no_java_or_block_oracle_repeated=True)
(O/'verification.json').write_text(json.dumps(report,indent=2)+'\n')
print('2 unchanged native schemas validated to explicit SNP blocker; 17 malformed profiles rejected; 2 invariance checks and duplicate-sample check passed')
