"""Compare independent assembly/PairHMM deletion numbers; never publish a gVCF."""
import argparse, ast, hashlib, json, os, subprocess
from pathlib import Path
import pysam
p=argparse.ArgumentParser(description=__doc__)
for k in ('fixture','baseline','bin-dir','output'): p.add_argument('--'+k,type=Path,required=True)
a=p.parse_args(); b=a.baseline.resolve(); o=a.output.resolve(); bins=a.bin_dir.resolve()
for n,h in json.loads((b/'sha256.json').read_text()).items():
 assert hashlib.sha256((b/n).read_bytes()).hexdigest()==h,n
o.mkdir(exist_ok=False)
cmd=[str(bins/'check_deletion_likelihood_dev'),str(a.fixture.resolve()/'ref.fa'),str(b/'DEL.bam'),'artificialHigh:900-1400']
r=subprocess.run(cmd,capture_output=True,text=True,env=os.environ|{'PATH':''}); assert r.returncode==0,r.stderr
(o/'numeric.tsv').write_text(r.stdout)
x=r.stdout.splitlines()[1].split('\t')
# Oracle opened only after independent Rust execution. No final record is an input.
with pysam.VariantFile(str(b/'broad.g.vcf')) as f:
 records=list(f); variants=[v for v in records if v.alts!=('<NON_REF>',)]
assert len(variants)==1
v=variants[0]; s=v.samples['DEL']
assert (int(x[0]),x[1],x[2])==(v.pos,v.ref,v.alts[0])
assert tuple(ast.literal_eval(x[3][5:-1]))==s['GT']
assert min(99,int(x[4]))==s['GQ']
assert tuple(ast.literal_eval(x[5][5:-1]))==s['AD']
assert tuple(ast.literal_eval(x[6]))==s['PL']
assert int(x[7])==s['DP'] # fixture-specific locus coverage, not general DP equivalence
product=o/'unsupported.g.vcf'
q=subprocess.run([str(bins/'check_rust_caller_product_dev'),*cmd[1:],str(product),'2'],capture_output=True,text=True)
assert q.returncode!=0 and 'one isolated SNP required' in q.stderr and not product.exists()
(o/'producer-rejection.log').write_text(q.stderr)
bad=o/'truncated.bam'; bad.write_bytes((b/'DEL.bam').read_bytes()[:80])
q=subprocess.run([cmd[0],cmd[1],str(bad),cmd[3]],capture_output=True,text=True)
assert q.returncode!=0 and not q.stdout
(o/'bad-input.log').write_text(q.stderr)
result={'numeric_command':cmd,'matched':['POS','REF','ALT','GT','GQ capped at 99','AD','six NON_REF PL'],'matrix_evidence_equals_fixture_DP':30,'Broad_rows':len(records),'Rust_gVCF_produced':False,'remaining':['QUAL and INFO','indel reference-confidence blocks','full deletion gVCF and downstream chain'],'default_changed':False,'malformed_BAM_rejected':True}
(o/'results.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps(result))
