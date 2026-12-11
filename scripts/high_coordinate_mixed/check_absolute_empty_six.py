"""Restricted empty six-ploid Caller proof, not three-sample downstream admission."""
import argparse,concurrent.futures,hashlib,json,os,subprocess
from pathlib import Path
import pysam
p=argparse.ArgumentParser()
for n in ('fixture','oracle','bin-dir','output'):p.add_argument('--'+n,type=Path,required=True)
a=p.parse_args();f=a.fixture.resolve();o=a.oracle.resolve();b=a.bin_dir.resolve();out=a.output.resolve();out.mkdir(exist_ok=False)
for root,manifest in [(f,'input-sha256.json'),(f,'sha256.json'),(o,'sha256.json')]:
 for n,h in json.loads((root/manifest).read_text()).items():
  with (root/n).open('rb') as x:assert hashlib.file_digest(x,'sha256').hexdigest()==h
commands=[]
def run(tool,bam,target,label):
 cmd=[str(b/tool),str(f/'ref.fa'),str(bam),'artificialHigh:536871312-536872312',str(target)];commands.append(cmd);r=subprocess.run(cmd,capture_output=True,text=True,env=os.environ|{'PATH':''});(out/(label+'.log')).write_text(r.stdout+r.stderr);return r
rows=lambda p:[l for l in p.read_text().splitlines() if not l.startswith('#')]
def positive():
 t=out/'empty.g.vcf';r=run('check_absolute_empty_six_dev',o/'EMPTY6.bam',t,'empty');assert r.returncode==0,r.stderr;assert 'full reference audits: 1' in r.stderr;assert rows(t)==rows(o/'EMPTY6.g.vcf')
 with pysam.VariantFile(str(t)) as h:
  assert list(h.header.samples)==['EMPTY6'];rs=list(h);assert len(rs)==1;assert len(rs[0].samples['EMPTY6']['PL'])==7
 old=t.read_bytes();r=run('check_absolute_empty_six_dev',o/'EMPTY6.bam',t,'existing');assert r.returncode!=0 and t.read_bytes()==old
 return {'exact_rows':len(rows(t)),'sample':'EMPTY6','audits':1}
def negative():
 t=out/'covered.must-not-exist';r=run('check_absolute_empty_six_dev',f/'REF.bam',t,'covered');assert r.returncode!=0 and not t.exists();return r.stderr.strip()
def old_reference():
 t=out/'reference.g.vcf';r=run('check_absolute_six_reference_dev',f/'REF.bam',t,'old-reference');assert r.returncode==0,r.stderr;assert rows(t)==rows(f/'REF-full.g.vcf');return len(rows(t))
with concurrent.futures.ThreadPoolExecutor(max_workers=3) as pool:
 jobs=[pool.submit(fn) for fn in [positive,negative,old_reference]];values=[j.result() for j in jobs]
# Current installed merge entry remains a pair; all three requested permutations fail before publication.
rejections=[]
roles={'TWO':'snp','REF':'reference','EMPTY6':'reference'}
# Do not pass Broad products as Rust inference inputs: this check has no inputs at all,
# only the concrete arity guard. The downstream semantic stage is deliberately not attempted.
for order in [('TWO','REF','EMPTY6'),('EMPTY6','TWO','REF'),('REF','EMPTY6','TWO')]:
 target=out/('-'.join(order)+'.must-not-exist');cmd=[str(b/'check_absolute_two_snp_merge_dev'),str(f/'ref.fa'),'artificialHigh','536871312','536872312']+sum([[roles[s],'unopened-placeholder.bam','unopened-placeholder.g.vcf'] for s in order],[])+[str(target)];r=subprocess.run(cmd,capture_output=True,text=True,env=os.environ|{'PATH':''});assert r.returncode!=0 and not target.exists();rejections.append({'order':order,'arity_error':r.stderr.strip()})
report={'Caller':values[0],'covered_rejected':values[1],'old_covered_rows_exact':values[2],'three_sample_entry':rejections,'downstream_Rust_computed':False,'default_CLI_changed':False}
(out/'results.json').write_text(json.dumps(report,indent=2)+'\n');(out/'commands.json').write_text(json.dumps(commands,indent=2)+'\n');print(json.dumps(report))
