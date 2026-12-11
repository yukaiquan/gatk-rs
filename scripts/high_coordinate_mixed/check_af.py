"""Pinned AF API versus independent Rust, with separate final-field comparison."""
from pathlib import Path
import argparse,ast,hashlib,json,subprocess
p=argparse.ArgumentParser(description=__doc__)
for name in ('workdir','jar','checker','output'):p.add_argument('--'+name,type=Path,required=True)
a=p.parse_args();w=a.workdir.resolve();out=a.output.resolve();out.mkdir(exist_ok=False)
assert hashlib.file_digest(a.jar.open('rb'),'sha256').hexdigest()=='882e180707e0e6887885853fc486fa54098620fe9a80bdcdaaa655c7e3861365'
files=[w/'audit'/f'{s}-{o}.g.vcf' for s in ('first','second') for o in ('ABC','CBA')]
def run(cmd,name):
 q=subprocess.run(list(map(str,cmd)),capture_output=True,text=True);(out/(name+'.tsv')).write_text(q.stdout);(out/(name+'.log')).write_text(q.stderr);assert q.returncode==0,q.stderr;return q.stdout
java=run(['java','-cp',a.jar.resolve(),Path(__file__).with_name('AfProbe.java').resolve(),*files],'broad')
rust=run([a.checker.resolve(),w/'fixture/ref.fa',*files],'rust')
parse=lambda text:{tuple(f[:3]):(float(f[3]),ast.literal_eval(f[4])) for line in text.splitlines() if (f:=line.split('\t'))}
j=parse(java);r=parse(rust);errors=[]
for key,(qual,mle)in r.items():
 jq,jm=j[key];assert mle==jm and abs(qual-jq)<1e-9,(key,qual,jq,mle,jm);errors.append(abs(qual-jq))
final=[]
for file in files:
 for line in file.with_name(file.name.replace('.g.vcf','.vcf')).read_text().splitlines():
  if line.startswith('#'):continue
  f=line.split('\t');info=dict(x.split('=',1) for x in f[7].split(';') if '=' in x)
  qual,mle=r[(file.name,f[1],'trim-nonref')];expected=list(map(int,info['MLEAC'].split(',')))
  assert mle==expected and f'{qual:.2f}'==f[5],(qual,f[5],mle,expected)
  final.append({'file':file.name,'pos':int(f[1]),'qual':qual,'broad_qual':f[5],'mleac':mle})
key=('first-ABC.g.vcf','1168');raw=r[(*key,'all')][0];omitted=r[(*key,'omit-dp0')][0];trimmed=r[(*key,'trim-nonref')][0]
assert abs(raw-trimmed)>.1 and abs(raw-omitted)>2
assert j[(*key,'missing-dp0-pl')]==j[(*key,'omit-dp0')]
report={'api_comparisons':len(r),'maximum_absolute_qual_error':max(errors),'api_qual_tolerance':1e-9,'mle_tolerance':'exact integers','final_comparisons':final,'distinguishing_deletion_qual':{'raw_NON_REF':raw,'omitted_DP0':omitted,'trimmed_NON_REF':trimmed},'not_verified':['MLEAF','automatic ALT thresholds','all INFO','full CLI joint genotyping']}
(out/'results.json').write_text(json.dumps(report,indent=2)+'\n');print(json.dumps(report,indent=2))
