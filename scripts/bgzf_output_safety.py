#!/usr/bin/env python3
"""Compressed destinations preserve prior data on late input, alias, index and publication failures."""
import hashlib,json,pathlib,subprocess
from bam_fixtures import bgzf
root=pathlib.Path(__file__).resolve().parents[1];w=root/'tests/work/bgzf-output-safety';w.mkdir(parents=True,exist_ok=True)
b=subprocess.run([str(root/'scripts/cargo-local'),'build','--locked','--message-format=json'],capture_output=True,text=True,check=True);binary=next(json.loads(x)['executable'] for x in b.stdout.splitlines() if json.loads(x).get('executable'))
h='##fileformat=VCFv4.2\n##contig=<ID=1,length=100>\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n';row='1\t1\t.\tA\tG\t30\tPASS\t.\n';source=w/'in.vcf';source.write_text(h+row);bad=w/'bad.vcf';bad.write_text(h+row+row.replace('\t1\t','\tbad\t',1));gz=w/'in.vcf.gz';gz.write_bytes(bgzf(source.read_bytes(),31))
jar=root/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar';assert hashlib.file_digest(jar.open('rb'),'sha256').hexdigest()==json.loads((root/'docs/upstream-lock.json').read_text())['local_jar_sha256'];p=subprocess.run(['java','-XX:-UsePerfData','-jar',str(jar),'IndexFeatureFile','-I',str(gz)],capture_output=True);assert p.returncode==0,p.stderr
large=w/'large.vcf'
with large.open('w') as f:
 f.write(h)
 for i in range(1025):f.write(row.replace('\t.\tA','\t'+'x'*65536+'\tA'))
def args(tool,path,out):
 if tool=='GatherVcfs':return [tool,'-I',str(path),'-O',str(out),'--CREATE_INDEX','false']
 return [tool,'-V',str(path),'-O',str(out),'-OVI','false','--add-output-vcf-command-line','false']+(['-filter','QUAL < 40.0','--filter-name','low'] if tool=='VariantFiltration' else [])
report=[]
for tool in ['SelectVariants','VariantFiltration','GatherVcfs']:
 for case in ['late_error','idx','tbi','csi','directory','missing_parent','same','symlink','hardlink','uncompressed_budget','wrong_suffix']:
  out=w/(tool+'_'+case+('.gz' if case=='wrong_suffix' else '.vcf.gz'));path=bad if case=='late_error' else large if case=='uncompressed_budget' else source
  if out.is_file() or out.is_symlink():out.unlink()
  previous=b'previous binary\x00\xff\n'
  if case=='directory':out.mkdir(exist_ok=True)
  elif case=='missing_parent':out=w/'absent_parent'/out.name
  elif case in ['same','symlink','hardlink']:
   path=gz
   if case=='same':out=gz
   elif case=='symlink':out.symlink_to(gz)
   else:out.hardlink_to(gz)
   previous=gz.read_bytes()
  else:out.write_bytes(previous)
  if case in ['idx','tbi','csi']:pathlib.Path(str(out)+'.'+case).write_bytes(b'index')
  before=path.read_bytes();p=subprocess.run([binary]+args(tool,path,out),capture_output=True,timeout=60)
  code=3 if case=='late_error' else 2 if case in ['directory','missing_parent','uncompressed_budget'] else 1
  preserved=out.is_dir() if case=='directory' else not out.exists() if case=='missing_parent' else out.read_bytes()==previous
  good=p.returncode==code and preserved and path.read_bytes()==before and not list(w.glob('.gatk-rust-vcf-*.tmp'))
  if case in ['idx','tbi','csi']:good &= pathlib.Path(str(out)+'.'+case).read_bytes()==b'index'
  report.append(dict(tool=tool,case=case,exit=p.returncode,**{'pass':good}));print(tool,case,good,flush=True)
(root/'docs/bgzf-output-safety-results.json').write_text(json.dumps(report,indent=2)+'\n');assert all(r['pass'] for r in report),[r for r in report if not r['pass']]
