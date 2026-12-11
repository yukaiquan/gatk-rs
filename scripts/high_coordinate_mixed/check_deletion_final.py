"""Cold bounded Rust deletion chain; final oracle used only after execution."""
import argparse,hashlib,json,subprocess,sys,os
from pathlib import Path
import pysam
p=argparse.ArgumentParser(description=__doc__)
for k in ('fixture','baseline','oracle','bin-dir','output'):p.add_argument('--'+k,type=Path,required=True)
a=p.parse_args();o=a.output.resolve();b=a.baseline.resolve();bins=a.bin_dir.resolve();ref=(a.fixture/'ref.fa').resolve()
for n,h in json.loads((a.oracle/'sha256.json').read_text()).items():assert hashlib.sha256((a.oracle/n).read_bytes()).hexdigest()==h
# First two stages actually run; no saved Broad records are fed to Rust.
subprocess.run([sys.executable,str(Path(__file__).with_name('check_deletion_pair.py')),'--fixture',str(a.fixture),'--baseline',str(b),'--bin-dir',str(bins),'--output',str(o)],check=True)
commands=[]
def call(label,order,merged):
 target=o/(label+'.final.vcf');cmd=[str(bins/'check_mixed_fields_dev'),'--vcf-deletion-pair-v1',str(ref),'artificialHigh','900','1400',str(merged)]
 for n in order:cmd += [('deletion' if n=='DEL' else 'reference'),str(b/(n+'.bam')),str(o/(n+'.g.vcf'))]
 cmd+=[str(target)];commands.append(cmd);q=subprocess.run(cmd,capture_output=True,text=True,env=os.environ|{'PATH':''});(o/(label+'.final.log')).write_text(q.stdout+q.stderr);return q,target
rows=lambda p:[l for l in p.read_text().splitlines() if not l.startswith('#')]
def canonical(row):
 c=row.split('\t');c[7]=';'.join(sorted(c[7].split(';')));return c
results=[]
for label,order in [('DR',['DEL','D2']),('RD',['D2','DEL'])]:
 q,t=call(label,order,o/(label+'.g.vcf'));assert q.returncode==0,q.stderr
 actual=rows(t);expected=rows(a.oracle/(label+'.final.vcf'));assert len(actual)==len(expected)==1
 assert canonical(actual[0])==canonical(expected[0])
 with pysam.VariantFile(str(t)) as f:
  r=next(f);assert r.pos==1169 and r.ref=='TG' and r.alts==('T',)
  assert r.info['AC']==(1,) and r.info['AN']==4 and r.info['AF']==(.25,) and r.info['MLEAF']==(.25,)
  assert r.samples['D2']['GT']==(0,0) and r.samples['DEL']['GT']==(0,1)
  assert r.samples['D2']['PL']==(0,90,1313) and r.samples['DEL']['PL']==(517,0,516)
  assert next(f,None) is None
 old=t.read_bytes();q,t=call(label,order,o/(label+'.g.vcf'));assert q.returncode!=0 and t.read_bytes()==old
 results.append({'order':label,'all_fields_exact':True,'literal_row_equal':actual==expected,'final_records':1,'star_record_emitted':False})
original=(o/'DR.g.vcf').read_text()
for label,text in [('late-truncation',original.rsplit('\n',2)[0]+'\n'),('PL',original.replace('517,0,516,562,561,1123','517,0,516,562,561,1122')),('star',original.replace('*,<NON_REF>','A,<NON_REF>')),('source',original.replace('gatkrs-offline-mixed-merge-development','CombineGVCFs'))]:
 path=o/(label+'.merged');path.write_text(text);q,t=call(label,['DEL','D2'],path);assert q.returncode!=0 and not t.exists()
(o/'final-commands.json').write_text(json.dumps(commands,indent=2)+'\n')
r={'orders':results,'QUAL':508.88,'AC':1,'AN':4,'AF':.25,'MLEAC':1,'MLEAF':.25,'HTSlib':pysam.__samtools_version__,'differences':['INFO key order only'],'negatives':['existing output both orders','truncated merged','changed PL','changed star','false source'],'public_CLI_changed':False,'scope':'single artificial diploid one-base deletion plus covered reference'}
(o/'final-results.json').write_text(json.dumps(r,indent=2)+'\n');print(json.dumps(r))
