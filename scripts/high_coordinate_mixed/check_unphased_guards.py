"""Reject partial phase metadata without treating it as unphased evidence."""
import argparse,json,os,subprocess,hashlib
from pathlib import Path
p=argparse.ArgumentParser(description=__doc__)
for key in ('unphased','phased','binary','reference','output'):p.add_argument('--'+key,type=Path,required=True)
a=p.parse_args();out=a.output.resolve();out.mkdir(exist_ok=False);binary=a.binary.resolve();ref=a.reference.resolve();report={'negative':{},'commands':{}}
def run(label,source,dest,stage):
 cmd=[str(binary),stage,'-R',str(ref),'-V',str(source)]
 if stage=='CombineGVCFs':cmd+=['-V',str(a.unphased.resolve()/'R.Rust.g.vcf')]
 cmd+=['-O',str(dest),'--create-output-variant-index','false','--rust-experimental','true','--rust-input-mode','rust-pair']
 q=subprocess.run(cmd,capture_output=True,text=True,env=os.environ|{'PATH':''});(out/(label+'.log')).write_text(q.stdout+q.stderr);report['commands'][label]=cmd
 return q
for stage,name in [('CombineGVCFs','A.Rust.g.vcf'),('GenotypeGVCFs','A-R.Rust.g.vcf')]:
 for change in ('partial-PGT','dot-PGT','phased-GT-only','mixed-sites','strip-one-site','strip-fields-keep-GT','late-REF','wrong-contributor'):
  if stage=='CombineGVCFs' and change=='wrong-contributor':continue
  phased=change in ('strip-one-site','strip-fields-keep-GT')
  origin=(a.phased if phased else a.unphased)/name
  lines=origin.read_text().splitlines();seen=0
  for i,line in enumerate(lines):
   if line.startswith('#'):continue
   f=line.split('\t')
   if f[4]=='<NON_REF>':
    if change=='late-REF' and i==len(lines)-1:f[3]='N';lines[i]='\t'.join(f)
    continue
   seen+=1
   if seen!=2:continue
   keys=f[8].split(':');samples=[dict(zip(keys,v.split(':'))) for v in f[9:]]
   if change in ('partial-PGT','dot-PGT'):
    keys.append('PGT')
    for j,s in enumerate(samples):s['PGT']='0|1' if change=='partial-PGT' and j==0 else '.'
   elif change=='phased-GT-only':samples[0]['GT']='0|1' if stage=='CombineGVCFs' else '.|.'
   elif change=='mixed-sites':
    donor=next(l for l in (a.phased/name).read_text().splitlines() if not l.startswith('#') and l.split('\t')[1]==f[1])
    df=donor.split('\t');keys=df[8].split(':');samples=[dict(zip(keys,v.split(':'))) for v in df[9:]]
   elif change=='wrong-contributor':samples[0],samples[1]=samples[1],samples[0]
   elif phased:
    keys=[k for k in keys if k not in ('PGT','PID','PS')]
    if change=='strip-one-site':samples[0]['GT']='0/1' if stage=='CombineGVCFs' else './.'
   f[8]=':'.join(keys);f[9:]=[':'.join(s.get(k,'.') for k in keys) for s in samples];lines[i]='\t'.join(f)
  label=stage+'-'+change;source=out/(label+'.g.vcf');source.write_text('\n'.join(lines)+'\n');dest=out/(label+('.output.g.vcf' if stage=='CombineGVCFs' else '.output.vcf'))
  q=run(label,source,dest,stage);report['negative'][label]={'code':q.returncode,'output':dest.exists(),'error':q.stderr.strip()};(out/'results.json').write_text(json.dumps(report,indent=2)+'\n');assert q.returncode==2 and not dest.exists(),label
 for order in ('A-R','R-A'):
  suffix='.g.vcf' if stage=='CombineGVCFs' else '.vcf';dest=out/(stage+'-'+order+'.existing'+suffix);original=(a.unphased/(order+'.Rust'+suffix)).read_bytes();dest.write_bytes(original)
  source=a.unphased/name;q=run(stage+'-'+order+'-existing',source,dest,stage);assert q.returncode==2 and dest.read_bytes()==original
report['complete']=True;(out/'results.json').write_text(json.dumps(report,indent=2)+'\n');print('15 phase/late-row failures rejected; 4 existing outputs unchanged')
