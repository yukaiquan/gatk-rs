"""Cold Rust files -> replay-admitted merge -> independent genotype; no oracle runtime input."""
import argparse,json,subprocess,os,math,hashlib
from pathlib import Path
import pysam
p=argparse.ArgumentParser(description=__doc__)
for k in ('fixture','baseline','bin-dir','output'):p.add_argument('--'+k,type=Path,required=True)
p.add_argument('--baseline-manifest',type=Path,default=Path(__file__).with_name('rust-chain-v1-sha256.json'))
a=p.parse_args();w=a.fixture.resolve();b=a.baseline.resolve();out=a.output.resolve();bins=a.bin_dir.resolve();out.mkdir(exist_ok=False)
for n,h in json.loads(a.baseline_manifest.read_text()).items():
 assert hashlib.sha256((b/n).read_bytes()).hexdigest()==h,n
for n,h in json.loads(Path(__file__).with_name('hexaploid-caller-sha256.json').read_text())['inputs'].items():
 assert hashlib.sha256((w/n).read_bytes()).hexdigest()==h,n
commands=[]
def run(cmd):
 commands.append(list(map(str,cmd)));return subprocess.run(commands[-1],env=os.environ|{'PATH':''},capture_output=True,text=True)
def rows(p):return [x for x in p.read_text().splitlines() if not x.startswith('#')]
# Baseline's BAM samples were created as distinct artificial RG/SM identities before either caller ran.
for pl,n in [(2,'D2'),(4,'T4'),(6,'H6')]:
 target=out/(n+'.g.vcf')
 cmd=[bins/'check_rust_caller_product_dev',w/'ref.fa',b/(n+'.bam'),'artificialHigh:900-1400',target,str(pl)]
 q=run(cmd);assert q.returncode==0,q.stderr
 assert rows(target)==rows(b/(n+'.broad.g.vcf'))
def merge(order,target,replace=None,reference=None):
 cmd=[bins/'check_rust_chain_merge_dev','--rust-caller-replay-v1',reference or w/'ref.fa','artificialHigh','900','1400']
 for pl,n in order:cmd += [str(pl),b/(n+'.bam'),replace if replace and n=='T4' else out/(n+'.g.vcf')]
 return run(cmd+[target])
def genotype(merged,target):return run([bins/'check_mixed_fields_dev','--vcf-window-v1',w/'ref.fa','artificialHigh','900','1400',merged,target])
reports=[];order=[(2,'D2'),(4,'T4'),(6,'H6')]
for label,seq in [('DTH',order),('HTD',order[::-1])]:
 m=out/(label+'.g.vcf');q=merge(seq,m);assert q.returncode==0,q.stderr
 assert rows(m)==rows(b/(label+'.broad.merged.g.vcf'))
 f=out/(label+'.vcf');q=genotype(m,f);assert q.returncode==0,q.stderr
 with pysam.VariantFile(str(f)) as x,pysam.VariantFile(str(b/(label+'.broad.final.vcf'))) as y:
  xx,yy=list(x),list(y);assert len(xx)==len(yy)==1
  for r,s in zip(xx,yy,strict=True):
   assert (r.contig,r.pos,r.alleles,r.id,tuple(r.filter))==(s.contig,s.pos,s.alleles,s.id,tuple(s.filter))
   assert math.isclose(r.qual,s.qual,abs_tol=1e-5) and set(r.info)==set(s.info)
   for k in r.info:
    rv=r.info[k];sv=s.info[k];rv=rv if isinstance(rv,tuple) else (rv,);sv=sv if isinstance(sv,tuple) else (sv,)
    for aa,bb in zip(rv,sv,strict=True):assert math.isclose(aa,bb,abs_tol=1e-5),(k,aa,bb)
   assert tuple(r.samples)==tuple(s.samples)
   for n in r.samples:assert dict(r.samples[n])==dict(s.samples[n]),n
 old=m.read_bytes();assert merge(seq,m).returncode!=0 and m.read_bytes()==old
 old=f.read_bytes();assert genotype(m,f).returncode!=0 and f.read_bytes()==old
 reports.append({'order':label,'merge_exact_rows':len(rows(m)),'final_all_fields':1,'final_literal_equal':rows(f)==rows(b/(label+'.broad.final.vcf'))})
original=(out/'T4.g.vcf').read_text()
mutations={'missing-contract':'\n'.join(l for l in original.splitlines() if not l.startswith('##gatkrs_replay_contract='))+'\n','contract-ploidy':original.replace(';ploidy=4;',';ploidy=6;'),'source':original.replace('gatk-rust-tetraploid-snp-development','HaplotypeCaller'),'version':original.replace('VCFv4.2','VCFv4.3'),'late-END':original.replace('END=1400','END=1399'),'late-truncation':'\n'.join(original.splitlines()[:-1])+'\n','sample':original.replace('\tT4\n','\tOther\n')}
for name,text in mutations.items():
 path=out/(name+'.g.vcf');path.write_text(text);target=out/(name+'.must-not-exist');q=merge(order,target,path);assert q.returncode!=0 and not target.exists();(out/(name+'.log')).write_text(q.stderr)
target=out/'missing-output';assert merge(order,target,out/'missing.g.vcf').returncode!=0 and not target.exists()
ref=out/'wrong.fa';ref.write_bytes((w/'ref.fa').read_bytes().replace(b'A',b'C',1))
(ref.with_suffix('.dict')).write_bytes((w/'ref.dict').read_bytes());Path(str(ref)+'.fai').write_bytes((w/'ref.fa.fai').read_bytes())
target=out/'wrong-ref-output';assert merge(order,target,reference=ref).returncode!=0 and not target.exists()
# Independent genotype still exhausts the real merge file and rejects late coverage damage.
late=out/'bad-merged.g.vcf';late.write_text((out/'DTH.g.vcf').read_text().replace('END=1400','END=1399'))
target=out/'bad-final.vcf';assert genotype(late,target).returncode!=0 and not target.exists()
(out/'commands.json').write_text(json.dumps(commands,indent=2)+'\n')
r={'callers_exact_rows':sum(len(rows(out/(n+'.g.vcf'))) for n in ['D2','T4','H6']),'orders':reports,'HTSlib':pysam.__samtools_version__,'negatives':list(mutations)+['missing product','wrong reference','late merged error','existing output'],'default_CLI_changed':False,'provenance':'exact replay from matching BAM/reference, not signature or authenticated author','fixture_sha256':{n:hashlib.sha256((b/n).read_bytes()).hexdigest() for n in ['D2.bam','T4.bam','H6.bam']}}
(out/'results.json').write_text(json.dumps(r,indent=2)+'\n');print(json.dumps(r))
