"""Replay-bound Rust trio finalization; frozen Broad files are comparison-only."""
import argparse, concurrent.futures, hashlib, json, os, subprocess
from pathlib import Path
import pysam
p=argparse.ArgumentParser()
for n in ('fixture','caller','empty','oracle','merge','bin-dir','output'):
 p.add_argument('--'+n,type=Path,required=True)
a=p.parse_args();f=a.fixture.resolve();c=a.caller.resolve();e=a.empty.resolve();o=a.oracle.resolve();m=a.merge.resolve();b=a.bin_dir.resolve();out=a.output.resolve();out.mkdir(exist_ok=False)
def sha(path):
 with path.open('rb') as h:return hashlib.file_digest(h,'sha256').hexdigest()
for root,manifest in [(f,'input-sha256.json'),(f,'sha256.json'),(o,'sha256.json')]:
 for name,digest in json.loads((root/manifest).read_text()).items():assert sha(root/name)==digest
parts={'TWO':['snps',str(f/'TWO.bam'),str(c/'TWO.g.vcf')],'REF':['covered',str(f/'REF.bam'),str(c/'REF.g.vcf')],'EMPTY6':['empty',str(o/'EMPTY6.bam'),str(e/'empty.g.vcf')]}
prefix=[str(b/'check_absolute_empty_trio_genotype_dev'),str(f/'ref.fa'),'artificialHigh','536871312','536872312'];commands=[]
def run(cmd,label):
 commands.append(cmd);r=subprocess.run(cmd,capture_output=True,text=True,env=os.environ|{'PATH':''});(out/(label+'.log')).write_text(r.stdout+r.stderr);return r
rows=lambda path:[s for s in path.read_text().splitlines() if not s.startswith('#')]
def normalized(line):
 v=line.split('\t');v[7]=dict(x.split('=',1) for x in v[7].split(';'));return v
orders=[('TWO','REF','EMPTY6'),('EMPTY6','TWO','REF'),('REF','EMPTY6','TWO')]
def positive(order):
 label='-'.join(order);merged=m/(label+'.g.vcf');dest=out/(label+'.vcf');cmd=prefix+[str(merged)]+sum([parts[s] for s in order],[])+[str(dest)]
 r=run(cmd,label);assert r.returncode==0,r.stderr;assert 'full reference audits: 1' in r.stderr
 actual,expected=rows(dest),rows(o/(label+'.vcf'));assert len(actual)==len(expected)==2
 assert list(map(normalized,actual))==list(map(normalized,expected)),(actual,expected)
 with pysam.VariantFile(str(dest)) as h:
  assert list(h.header.samples)==['EMPTY6','REF','TWO'];records=list(h)
  for record in records:
   z=record.samples['EMPTY6'];assert z['GT']==(None,)*6
   assert all(z.get(key) is None or (isinstance(z.get(key),tuple) and all(v is None for v in z.get(key))) for key in ['AD','DP','GQ','PL'])
   assert record.info['AN']==12 and record.info['AC']==(3,) and record.info['MLEAC']==(3,)
 digest=sha(dest);r=run(cmd,label+'-existing');assert r.returncode!=0 and sha(dest)==digest
 return {'order':order,'all_final_fields_equal':2,'only_normalization':'INFO key order','full_reference_audits':1,'AN':12,'empty_GT':'six no-calls, other FORMAT absent','sha256':digest}
with concurrent.futures.ThreadPoolExecutor(max_workers=3) as pool:results=list(pool.map(positive,orders))
# Reuse the independently generated same-name empty BAM/product from merge acceptance.
changed=out/'changed.g.vcf';lines=(m/'TWO-REF-EMPTY6.g.vcf').read_text().splitlines();i=next(i for i in range(len(lines)-1,-1,-1) if not lines[i].startswith('#') and lines[i].split('\t')[4]!='<NON_REF>');cols=lines[i].split('\t');fmt=cols[8].split(':');v=cols[-1].split(':');pl=v[fmt.index('PL')].split(',');pl[0]=str(int(pl[0])+1);v[fmt.index('PL')]=','.join(pl);cols[-1]=':'.join(v);lines[i]='\t'.join(cols);changed.write_text('\n'.join(lines)+'\n')
truncated=out/'truncated.g.vcf';truncated.write_text('\n'.join(lines[:-1])+'\n')
cases=[]
for label,merged,empty,start,end in [
 ('late-PL',changed,parts['EMPTY6'],'536871312','536872312'),
 ('truncated',truncated,parts['EMPTY6'],'536871312','536872312'),
 ('duplicate',m/'TWO-REF-EMPTY6.g.vcf',['empty',str(m/'duplicate.bam'),str(m/'duplicate.g.vcf')],'536871312','536872312'),
 ('wrong-window',m/'TWO-REF-EMPTY6.g.vcf',parts['EMPTY6'],'536871313','536872312'),
 ('wrong-receipt',m/'TWO-REF-EMPTY6.g.vcf',['empty',str(o/'EMPTY6.bam'),str(m/'changed.g.vcf')],'536871312','536872312'),
 ('cross-window-budget',m/'TWO-REF-EMPTY6.g.vcf',parts['EMPTY6'],'536871312','536874312')]:
 cmd=prefix.copy();cmd[3:5]=[start,end];dest=out/(label+'.must-not-exist');cmd += [str(merged)]+parts['TWO']+parts['REF']+empty+[str(dest)];cases.append((label,cmd,dest))
def negative(case):
 label,cmd,dest=case;r=run(cmd,label);assert r.returncode!=0 and not dest.exists();return label,r.stderr.strip()
with concurrent.futures.ThreadPoolExecutor(max_workers=3) as pool:neg=dict(pool.map(negative,cases))
assert 'duplicate sample' in neg['duplicate']
assert 'persisted trio merge/replay mismatch' in neg['late-PL']
report={'results':results,'negatives':neg,'Rust_input':'persisted own merge and BAM/CSI-bound three Caller products','Broad':'frozen independent oracle, comparison only','output':'plain VCF, no native CSI claim','default_CLI_changed':False}
(out/'results.json').write_text(json.dumps(report,indent=2)+'\n');(out/'commands.json').write_text(json.dumps(commands,indent=2)+'\n');print(json.dumps(report))
