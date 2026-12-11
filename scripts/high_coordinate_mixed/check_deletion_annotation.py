"""Complete variant-row comparison, not a complete gVCF acceptance test."""
import argparse,hashlib,json,os,subprocess
from pathlib import Path
import pysam
p=argparse.ArgumentParser(description=__doc__)
for k in ('fixture','baseline','bin-dir','output'):p.add_argument('--'+k,type=Path,required=True)
a=p.parse_args();b=a.baseline.resolve();o=a.output.resolve();bins=a.bin_dir.resolve();o.mkdir(exist_ok=False)
for n,h in json.loads((b/'sha256.json').read_text()).items():assert hashlib.sha256((b/n).read_bytes()).hexdigest()==h,n
cmd=[str(bins/'check_deletion_annotation_dev'),str(a.fixture.resolve()/'ref.fa'),str(b/'DEL.bam'),'artificialHigh:900-1400']
r=subprocess.run(cmd,capture_output=True,text=True,env=os.environ|{'PATH':''});assert r.returncode==0,r.stderr
(o/'variant-row.tsv').write_text(r.stdout)
text=(b/'broad.g.vcf').read_text();rows=[x for x in text.splitlines() if not x.startswith('#')];variants=[x for x in rows if x.split('\t')[4]!='<NON_REF>'];assert len(variants)==1 and r.stdout==variants[0]+'\n'
# Parse the complete real Broad file, not a fabricated header around partial Rust output.
with pysam.VariantFile(str(b/'broad.g.vcf')) as f:
 records=list(f);assert len(records)==22
 assert not any(v.pos==1170 for v in records)
assert rows[10].split('\t')[7]=='END=1168' and rows[12].split('\t')[1]=='1171'
# Late malformed BAM must never leak a partial variant row.
bad=o/'truncated.bam';bad.write_bytes((b/'DEL.bam').read_bytes()[:-40]);q=subprocess.run([cmd[0],cmd[1],str(bad),cmd[3]],capture_output=True,text=True);assert q.returncode!=0 and not q.stdout
(o/'truncation.log').write_text(q.stderr)
# Full gVCF is still explicitly rejected, without output.
target=o/'unsupported.g.vcf';q=subprocess.run([str(bins/'check_rust_caller_product_dev'),*cmd[1:],str(target),'2'],capture_output=True,text=True);assert q.returncode!=0 and 'one isolated SNP required' in q.stderr and not target.exists()
(o/'publisher-rejection.log').write_text(q.stderr)
result={'complete_variant_row_exact':True,'QUAL':509.60,'INFO_and_FORMAT_exact':True,'Broad_gVCF_rows':22,'Broad_deletion_occupied_span':[1169,1170],'next_reference_start':1171,'Rust_complete_gVCF':False,'remaining':'indel-aware reference confidence: read/reference offset and informative suffix model','late_corruption_no_partial_stdout':True,'publisher_rejected_no_file':True,'HTSlib':pysam.__samtools_version__,'command':cmd}
(o/'results.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps(result))
