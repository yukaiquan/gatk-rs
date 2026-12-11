"""Installed Rust Caller cold run: locked artificial BAM, no Java runtime or oracle input."""
import argparse,hashlib,json,os,subprocess
from pathlib import Path
import pysam
p=argparse.ArgumentParser(description=__doc__)
for k in ('fixture','oracle','binary','output'):p.add_argument('--'+k,type=Path,required=True)
a=p.parse_args();w=a.fixture.resolve();o=a.output.resolve();binary=a.binary.resolve()
m=json.loads(Path(__file__).with_name('caller-cold-sha256.json').read_text())
for n,h in m['inputs'].items():assert hashlib.sha256((w/n).read_bytes()).hexdigest()==h,n
assert hashlib.sha256(a.oracle.read_bytes()).hexdigest()==m['oracle_sha256']
o.mkdir(exist_ok=False);commands=[]
def call(label,interval,extra=()):
 target=o/(label+'.g.vcf');cmd=[str(binary),'HaplotypeCaller','--rust-experimental','true','-R',str(w/'ref.fa'),'-I',str(w/'A.bam'),'-L',interval,'-ERC','GVCF','-O',str(target),'--create-output-variant-index','false',*extra];commands.append(cmd)
 q=subprocess.run(cmd,env=os.environ|{'PATH':''},capture_output=True,text=True);(o/(str(len(commands))+'-'+label+'.log')).write_text(q.stdout+q.stderr);return q,target
q,target=call('cold','artificialHigh:900-1400');assert q.returncode==0,q.stderr
# Broad output is opened only for comparison after the independent Rust process exits.
def rows(p):return [l for l in p.read_text().splitlines() if not l.startswith('#')]
actual=rows(target);expected=rows(a.oracle);assert actual==expected and len(actual)==22
assert '##source=gatk-rust-isolated-snp-development\n' in target.read_text()
with pysam.VariantFile(str(target)) as f:
 records=list(f);assert len(records)==22
 variants=[r for r in records if r.alts!=('<NON_REF>',)];assert len(variants)==1
 s=variants[0].samples['A'];assert s['GT']==(0,1) and s['AD']==(15,15,0) and len(s['PL'])==6
old=target.read_bytes();q,_=call('cold','artificialHigh:900-1400');assert q.returncode!=0 and target.read_bytes()==old
for name,interval,extra,message in [
 ('read-boundary','artificialHigh:1145-1190',(), 'contain every retained read'),
 ('smoothing-boundary','artificialHigh:1101-1219',(), 'zero-evidence smoothing guard'),
 ('ploidy4','artificialHigh:900-1400',('--sample-ploidy','4'),'unsupported HaplotypeCaller argument'),
 ('ploidy6','artificialHigh:900-1400',('--sample-ploidy','6'),'unsupported HaplotypeCaller argument')]:
 q,t=call(name,interval,extra);assert q.returncode!=0 and message in q.stderr and not t.exists(),(name,q.stderr)
(o/'commands.json').write_text(json.dumps(commands,indent=2)+'\n')
r={'actual_Rust_Caller':True,'installed_binary_sha256':hashlib.sha256(binary.read_bytes()).hexdigest(),'PATH':'empty','data_rows_exact':22,'variant_records':1,'reference_blocks':21,'diploid':True,'htslib':pysam.__samtools_version__,'negative':['existing output unchanged','read containment','smoothing boundary','ploidy4','ploidy6'],'not_verified':['4/6 Caller','narrow 1145-1190 window','Rust Caller admission to offline merger','general BAM']}
(o/'results.json').write_text(json.dumps(r,indent=2)+'\n');print(json.dumps(r))
