"""Independent Broad final oracle and Rust persisted-merge replay; artificial fixture only."""
import argparse, hashlib, json, os, subprocess
from pathlib import Path
import pysam
p=argparse.ArgumentParser(description=__doc__)
for k in ('fixture','deletion','baseline','merge','jar','binary','output'):
 p.add_argument('--'+k,type=Path,required=True)
a=p.parse_args(); o=a.output.resolve(); o.mkdir(exist_ok=False)
b=a.baseline.resolve(); m=a.merge.resolve(); ref=(a.fixture/'ref.fa').resolve()
locked={ref:'f3515e4ddd1dcd2856b20d8e2548ed319cb4eeab856cdc6a46a80992da02ad95',a.jar:'882e180707e0e6887885853fc486fa54098620fe9a80bdcdaaa655c7e3861365',b/'SIXDEL-SIXREF.broad.g.vcf':'2dfd015acbeca7cb2044278c7e4658a304c879873c3c110b54f3442428efeb3c',b/'SIXREF-SIXDEL.broad.g.vcf':'5426d0828e1abba47135575fc2e9530397bf943b02920383e23cc0ce83b846bc'}
def sha(p):
 h=hashlib.sha256()
 with p.open('rb') as f:
  for c in iter(lambda:f.read(1<<20),b''):h.update(c)
 return h.hexdigest()
for f,h in locked.items():assert sha(f)==h,(f,'hash mismatch')
for n,h in json.loads((b/'results.json').read_text())['hashes'].items():assert sha(b/n)==h,n
for n,h in json.loads((a.deletion/'results.json').read_text())['artifacts_sha256'].items():assert sha(a.deletion/n)==h,n
commands=[]
def run(label,cmd,rust=False):
 commands.append(cmd);q=subprocess.run(cmd,capture_output=True,text=True,env=os.environ|({'PATH':''} if rust else {}));(o/(label+'.log')).write_text(q.stdout+q.stderr);(o/'commands.json').write_text(json.dumps(commands,indent=2)+'\n');return q
orders=[['SIXDEL','SIXREF'],['SIXREF','SIXDEL']]
def rust(label,order,merged):
 target=o/(label+'.rust.vcf');cmd=[str(a.binary.resolve()),str(ref),'artificialHigh','536871812','536872312']
 for n in order:cmd += [('deletion' if n=='SIXDEL' else 'reference'),str((a.deletion/(n+'.bam')).resolve() if n=='SIXDEL' else b/(n+'.bam')),str(b/(n+'.rust.g.vcf'))]
 cmd += [str(merged),str(target)];return run(label if not target.exists() else label+'-exists',cmd,True),target
rows=lambda p:[x for x in p.read_text().splitlines() if not x.startswith('#')]
def canonical(row):
 c=row.split('\t');c[7]=';'.join(sorted(c[7].split(';')));return c
results=[]
for order in orders:
 label='-'.join(order);oracle=o/(label+'.broad.vcf')
 q=run(label+'-broad',['java','-Xmx512m','-jar',str(a.jar.resolve()),'GenotypeGVCFs','-R',str(ref),'-V',str(b/(label+'.broad.g.vcf')),'-OVI','false','-O',str(oracle)])
 assert q.returncode==0,q.stderr
 q,target=rust(label,order,m/(label+'.g.vcf'));assert q.returncode==0,q.stderr
 actual=rows(target);expected=rows(oracle)
 (o/(label+'.comparison.json')).write_text(json.dumps({'actual':actual,'oracle':expected},indent=2)+'\n')
 assert [canonical(x) for x in actual]==[canonical(x) for x in expected]
 with pysam.VariantFile(str(target)) as f:
  records=list(f);assert len(records)==1;r=records[0]
  assert r.pos==536872081 and r.ref=='TG' and r.alts==('T',)
  assert len(r.samples['SIXDEL']['GT'])==len(r.samples['SIXREF']['GT'])==6
  results.append({'order':order,'rows':len(actual),'all_fields_equal':True,'QUAL':r.qual,'AC':r.info['AC'],'AN':r.info['AN'],'MLEAC':r.info['MLEAC'],'GT':{n:r.samples[n]['GT'] for n in r.samples},'PL':{n:r.samples[n]['PL'] for n in r.samples},'star_only_emitted':False,'full_reference_audits':1})
 assert 'full reference audits: 1' in q.stderr
 old=target.read_bytes();q,_=rust(label,order,m/(label+'.g.vcf'));assert q.returncode!=0 and target.read_bytes()==old
original=(m/'SIXDEL-SIXREF.g.vcf').read_text()
negatives=[('late-truncation',original.rsplit('\n',2)[0]+'\n'),('PL',original.replace('517,38,8,0,8,38,516','517,38,8,0,8,38,515')),('star',original.replace('*,<NON_REF>','A,<NON_REF>')),('source',original.replace('gatkrs-offline-mixed-merge-development','CombineGVCFs'))]
for label,text in negatives:
 path=o/(label+'.merged');path.write_text(text);q,target=rust(label,orders[0],path);assert q.returncode!=0 and not target.exists();assert 'merge/replay mismatch' in q.stderr
source_negatives={}
base=next(c for c in commands if c[0]==str(a.binary.resolve()))
for label,changes in [('wrong-bam',{6:base[9]}),('duplicate-role',{8:base[5],9:base[6],10:base[7]}),('wrong-window',{4:'536872311'}),('wrong-receipt',{7:base[10]})]:
 cmd=base.copy()
 for i,v in changes.items():cmd[i]=v
 cmd[-1]=str(o/(label+'.absent'));q=run(label,cmd,True)
 assert q.returncode!=0 and not Path(cmd[-1]).exists()
 source_negatives[label]=q.stderr.strip()
r={'orders':results,'negatives':[n for n,_ in negatives]+['existing output both orders'],'source_negatives':source_negatives,'HTSlib':pysam.__samtools_version__,'format':'plain; no final CSI tested','public_CLI_changed':False,'input':'actual Rust Caller and persisted Rust merge, exactly replayed from original BAM/CSI','oracle':'fresh Broad Genotype on independently generated Broad merge','hashes':{f.name:sha(f) for f in o.glob('*.vcf')}}
(o/'results.json').write_text(json.dumps(r,indent=2)+'\n');print(json.dumps(r))
