#!/usr/bin/env python3
"""Whole unchanged native input -> Rust merge -> original genotype differential."""
import argparse,decimal,hashlib,json,pathlib,subprocess
R=pathlib.Path(__file__).resolve().parents[1]
p=argparse.ArgumentParser();p.add_argument('--fixture',type=pathlib.Path,default=R/'tests/work/native-gvcf-reproduced');p.add_argument('--out',required=True,type=pathlib.Path);a=p.parse_args()
D=a.fixture.resolve();O=a.out.resolve();O.mkdir(parents=True,exist_ok=False)
J=R/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar'
assert hashlib.sha256(J.read_bytes()).hexdigest()=='882e180707e0e6887885853fc486fa54098620fe9a80bdcdaaa655c7e3861365'
EX=R/'target/debug/examples/native_combine_gvcfs_dev'
inputs=[D/'A.g.vcf',D/'B.g.vcf'];ref=D/'ref.fa'
expected=json.loads((R/'native-gvcf-oracle/verification.json').read_text())['input_and_oracle_hashes']
before={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in inputs};assert all(expected[n]==v for n,v in before.items())
def run(cmd,env=None):return subprocess.run(list(map(str,cmd)),capture_output=True,text=True,timeout=120,env=env)
def ok(cmd,name,env=None):
 r=run(cmd,env);(O/(name+'.stderr')).write_text(r.stderr);assert r.returncode==0,(name,r.stderr[-4000:]);return r.stdout

def java(tool,extra,name):return ok(['java','-XX:-UsePerfData','-Xmx512m','-jar',J,tool,'-R',ref,*extra],name)
def rows(path):return [l for l in path.read_text().splitlines() if not l.startswith('#')]
def parsed(line):
 f=line.split('\t');info=dict(t.split('=',1) for t in f[7].split(';')) if f[7]!='.' else {}
 return dict(base=f[:7],info=info,format=f[8],samples=[dict(zip(f[8].split(':'),s.split(':'))) for s in f[9:]])
def numbers(info):return {k:tuple(decimal.Decimal(n) for n in v.split(',')) for k,v in info.items()}
rust,gold=O/'rust.g.vcf',O/'original.g.vcf'
ok([EX,ref,*inputs,rust],'rust',{'PATH':''})
ok([EX,ref,*reversed(inputs),O/'reverse.g.vcf'],'reverse',{'PATH':''});assert rust.read_bytes()==(O/'reverse.g.vcf').read_bytes()
java('CombineGVCFs',['-V',inputs[0],'-V',inputs[1],'-O',gold],'original-combine')
rr,gr=rows(rust),rows(gold);assert len(rr)==len(gr)==40
lexical=[]
for x,y in zip(rr,gr):
 rx,gy=parsed(x),parsed(y)
 assert rx['base']==gy['base'] and rx['format']==gy['format'] and rx['samples']==gy['samples'],(rx,gy)
 assert numbers(rx['info'])==numbers(gy['info']),(rx,gy)
 if rx['info']!=gy['info']:lexical.append(dict(position=rx['base'][1],rust=rx['info'],original=gy['info']))
for path,label in [(rust,'rust'),(gold,'original')]:java('GenotypeGVCFs',['-V',path,'-O',O/(label+'.vcf')],label+'-genotype')
assert rows(O/'rust.vcf')==rows(O/'original.vcf') and len(rows(O/'rust.vcf'))==1
# Locate GQ cap independently: raw genotype remains 100/465, writer accessor and
# serialization are 99. No producer file is rewritten for this probe.
ok(['java','-XX:-UsePerfData','-m','jdk.compiler/com.sun.tools.javac.Main','-proc:none','-cp',J,'-d',O,R/'native-gvcf-oracle/GqEncodingProbe.java'],'compile')
gq=ok(['java','-XX:-UsePerfData','-cp',str(O)+':'+str(J),'GqEncodingProbe',inputs[0]],'gq-probe')
gq_rows=[list(map(int,l.split())) for l in gq.splitlines()];assert gq_rows==[[99,99,99,99],[100,100,99,99],[465,465,99,99]],gq_rows
# Copies only: negative cases must fail, not silently discard annotations/SB.
text=inputs[0].read_text();native_snp=next(l for l in text.splitlines() if not l.startswith('#') and l.split('\t')[4]!='<NON_REF>')
mutations={
 'unknown_annotation':text.replace('BaseQRankSum=0.000;','X=1;BaseQRankSum=0.000;'),
 'missing_raw_mq':text.replace('RAW_MQandDP=86400,24;',''),
 'inconsistent_reverse_sb':text.replace(':12,0,12,0',':6,7,6,6'),
 'inconsistent_sb':text.replace(':12,0,12,0',':11,0,12,0'),
 'uncapped_gq100':text.replace(':24:99:465,',':24:100:465,'),
 'wrong_gq98':text.replace(':24:99:465,',':24:98:465,'),
 'phasing':text.replace('0/1:12,12,0','0|1:12,12,0'),
 'malformed_annotation':text.replace('BaseQRankSum=0.000','BaseQRankSum=NaN'),
 'missing_snp':text.replace(native_snp+'\n',''),
 'bad_profile':text.replace('Number=4,Type=Integer','Number=4,Type=Float'),
 'raw_depth_mismatch':text.replace('RAW_MQandDP=86400,24','RAW_MQandDP=86400,23'),
 'truncated':'bad',
}
for name,t in mutations.items():
 p=O/(name+'.g.vcf');p.write_text(t);dest=O/(name+'.out.g.vcf');snapshot=set(O.iterdir());r=run([EX,ref,p,inputs[1],dest],{'PATH':''});assert r.returncode==2 and not dest.exists() and set(O.iterdir())==snapshot,(name,r)
protection=[]
def refuse(dest):
 snapshot=set(O.iterdir());r=run([EX,ref,*inputs,dest],{'PATH':''});assert r.returncode==2 and set(O.iterdir())==snapshot,(dest,r);protection.append(dest.name)
old=O/'existing.g.vcf';old.write_bytes(b'keep');refuse(old);assert old.read_bytes()==b'keep'
link=O/'link.g.vcf';link.symlink_to(O/'absent');refuse(link);assert link.is_symlink()
directory=O/'directory.g.vcf';directory.mkdir();refuse(directory)
for n in ['wrong.vcf','wrong.g.vcf.gz','.g.vcf','missing/out.g.vcf']:refuse(O/n)
for suffix in ['.idx','.tbi','.csi']:
 dest=O/('sidecar'+suffix+'.g.vcf');side=pathlib.Path(str(dest)+suffix);side.symlink_to(O/'absent-index');refuse(dest);assert side.is_symlink()
assert before=={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in inputs}
headers=lambda p:set(l for l in p.read_text().splitlines() if l.startswith('##'))
report=dict(input_sha256=before,synthetic_only=True,merged_records=40,all_intermediate_fields_equal_except_numeric_spelling=lexical,final_row_exact=rows(O/'rust.vcf'),gq_encoding_probe=gq_rows,negative_inputs=list(mutations),publication_refusals=protection,original_only_header=[l for l in sorted(headers(gold)-headers(rust)) if not l.startswith('##GATKCommandLine')],rust_only_header=[l for l in sorted(headers(rust)-headers(gold)) if not l.startswith('##GATKCommandLine')],provenance_difference='Preserve each input command under a sample-suffixed ID; Rust source added; original CombineGVCFs command absent',source_snp=parsed(native_snp),merged_snp=next(parsed(l) for l in rr if l.split('\t')[4]!='<NON_REF>'))
(O/'verification.json').write_text(json.dumps(report,indent=2)+'\n')
print('40 complete intermediate records matched (numeric INFO spelling excepted); final VCF data row byte-exact; GQ writer cap located; 12 input and 10 publication refusals passed')
