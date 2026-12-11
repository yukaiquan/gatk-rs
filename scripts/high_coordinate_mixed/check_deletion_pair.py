"""Cold Rust Caller products -> replay-validated merge; Broad only for comparison."""
import argparse,hashlib,json,subprocess,os
from pathlib import Path
import pysam
p=argparse.ArgumentParser(description=__doc__)
for k in ('fixture','baseline','bin-dir','output'):p.add_argument('--'+k,type=Path,required=True)
a=p.parse_args();b=a.baseline.resolve();o=a.output.resolve();bins=a.bin_dir.resolve();ref=(a.fixture/'ref.fa').resolve()
for n,h in json.loads((b/'sha256.json').read_text()).items():assert hashlib.sha256((b/n).read_bytes()).hexdigest()==h,n
o.mkdir(exist_ok=False);commands=[]
def run(cmd,label):
 commands.append(cmd);r=subprocess.run(cmd,capture_output=True,text=True,env=os.environ|{'PATH':''});(o/(label+'.log')).write_text(r.stdout+r.stderr);return r
rows=lambda p:[l for l in p.read_text().splitlines() if not l.startswith('#')]
for n,ex,extra in [('DEL','check_deletion_gvcf_dev',[]),('D2','check_rust_caller_product_dev',['2'])]:
 cmd=[str(bins/ex),str(ref),str(b/(n+'.bam')),'artificialHigh:900-1400',str(o/(n+'.g.vcf')),*extra];q=run(cmd,n);assert q.returncode==0,q.stderr;assert rows(o/(n+'.g.vcf'))==rows(b/(n+'.broad.g.vcf'))
def merge(label,order,replacements=None):
 replacements=replacements or {};target=o/(label+'.g.vcf');cmd=[str(bins/'check_deletion_pair_merge_dev'),str(ref),'artificialHigh','900','1400']
 for n in order:cmd += [('deletion' if n=='DEL' else 'reference'),str(replacements.get(n+'-bam',b/(n+'.bam'))),str(replacements.get(n,o/(n+'.g.vcf')))]
 cmd+=[str(target)];return run(cmd,label),target
results=[]
for label,order in [('DR',['DEL','D2']),('RD',['D2','DEL'])]:
 q,t=merge(label,order);assert q.returncode==0,q.stderr
 expected=rows(b/(label+'.broad.g.vcf'));actual=rows(t)
 if actual!=expected:
  import difflib
  (o/(label+'.diff')).write_text('\n'.join(difflib.unified_diff(expected,actual)))
 assert actual==expected,(label,'see diff')
 with pysam.VariantFile(str(t)) as f:
  records=list(f);assert list(f.header.samples)==['D2','DEL'];star=next(v for v in records if v.pos==1170)
  assert star.alts==('*','<NON_REF>') and star.samples['DEL']['PL']==(517,0,516,562,561,1123)
  assert star.samples['D2']['PL']==(0,90,1313,90,1313,1313)
 results.append({'order':label,'exact_rows':len(actual),'star_POS':star.pos})
 old=t.read_bytes();q,again=merge(label,order);assert q.returncode!=0 and again.read_bytes()==old
original=(o/'DEL.g.vcf').read_text()
for label,text in [('source',original.replace('gatk-rust-single-deletion-development','HaplotypeCaller')),('late-END',original.replace('END=1400','END=1399')),('PL',original.replace('517,0,516,562,561,1123','517,0,516,562,561,1122'))]:
 path=o/(label+'.input');path.write_text(text);q,t=merge(label,['DEL','D2'],{'DEL':path});assert q.returncode!=0 and not t.exists()
q,t=merge('wrong-pair',['DEL','D2'],{'DEL-bam':b/'D2.bam'});assert q.returncode!=0 and not t.exists()
bad=o/'bad.bam';bad.write_bytes((b/'DEL.bam').read_bytes()[:-40]);q,t=merge('bad-EOF',['DEL','D2'],{'DEL-bam':bad});assert q.returncode!=0 and not t.exists()
(o/'commands.json').write_text(json.dumps(commands,indent=2)+'\n');r={'orders':results,'Caller_rows':{n:len(rows(o/(n+'.g.vcf'))) for n in ['DEL','D2']},'HTSlib':pysam.__samtools_version__,'empty_PATH':True,'negative':['no-clobber both orders','source spoof','late END','PL change','wrong BAM','late BAM truncation'],'genotyping_tested':False,'default_CLI_changed':False};(o/'results.json').write_text(json.dumps(r,indent=2)+'\n');print(json.dumps(r))
