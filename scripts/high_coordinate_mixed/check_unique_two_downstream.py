"""Real Broad oracle and independently replayed Rust two-SNP downstream proof."""
import argparse,hashlib,json,os,subprocess,concurrent.futures,shutil
from pathlib import Path
import pysam
p=argparse.ArgumentParser()
for n in ('fixture','caller','jar','bin-dir','output'):p.add_argument('--'+n,type=Path,required=True)
a=p.parse_args();f=a.fixture.resolve();c=a.caller.resolve();out=a.output.resolve();bins=a.bin_dir.resolve();out.mkdir(exist_ok=False)
def sha(p):
 with p.open('rb') as h:return hashlib.file_digest(h,'sha256').hexdigest()
for m in ['input-sha256.json','sha256.json']:
 for n,h in json.loads((f/m).read_text()).items():assert sha(f/n)==h
assert sha(a.jar)=='882e180707e0e6887885853fc486fa54098620fe9a80bdcdaaa655c7e3861365'
commands=[]
def run(cmd,label,rust=False):
 commands.append(cmd);r=subprocess.run(cmd,capture_output=True,text=True,env=os.environ|({'PATH':''} if rust else {}));(out/(label+'.log')).write_text(r.stdout+r.stderr);return r
java=['java','-Xmx512m','-jar',str(a.jar.resolve())]
# Broad source products were independently computed from these locked raw BAMs.
for order in [('TWO','REF'),('REF','TWO')]:
 label='-'.join(order);merged=out/('Broad-'+label+'.g.vcf');final=out/('Broad-'+label+'.vcf')
 cmd=java+['CombineGVCFs','-R',str(f/'ref.fa')]+sum([['-V',str(f/(s+'-full.g.vcf'))] for s in order],[])+['-O',str(merged),'-OVI','false'];r=run(cmd,'Broad-merge-'+label);assert r.returncode==0,r.stderr
 r=run(java+['GenotypeGVCFs','-R',str(f/'ref.fa'),'-V',str(merged),'-O',str(final),'-OVI','false'],'Broad-final-'+label);assert r.returncode==0,r.stderr
rows=lambda p:[l for l in p.read_text().splitlines() if not l.startswith('#')]
def fields(l):
 x=l.split('\t');x[7]=dict(t.split('=',1) for t in x[7].split(';'));return x
parts={s:['snp' if s=='TWO' else 'reference',str(f/(s+'.bam')),str(c/(s+'.g.vcf'))] for s in ['TWO','REF']}
prefix=[str(f/'ref.fa'),'artificialHigh','536871312','536872312']
def query(p):
 gz=Path(str(p)+'.gz');pysam.tabix_compress(str(p),str(gz));pysam.tabix_index(str(gz),preset='vcf',csi=True)
 with pysam.VariantFile(str(p)) as h:rs=list(h)
 qs=[]
 with pysam.VariantFile(str(gz)) as h:
  for pos in [536871311,536871312,536871611,536871612,536871613,536871900,536872080,536872081,536872082,536872312,536872313]:
   got=[str(r) for r in h.fetch('artificialHigh',pos-1,pos)];want=[str(r) for r in rs if r.start<pos and r.stop>=pos];assert got==want;qs.append([pos,len(got)])
 return gz,qs
def positive(order):
 label='-'.join(order);args=sum([parts[s] for s in order],[]);merge=out/(label+'.g.vcf');dest=out/(label+'.vcf')
 cmd=[str(bins/'check_absolute_two_snp_merge_dev')]+prefix+args+[str(merge)];r=run(cmd,'merge-'+label,True);assert r.returncode==0,r.stderr;assert 'full reference audits: 1' in r.stderr
 x,y=rows(merge),rows(out/('Broad-'+label+'.g.vcf'));assert x==y,('merge',label,next(((i,a,b) for i,(a,b) in enumerate(zip(x,y)) if a!=b),('length',len(x),len(y))))
 gz,qm=query(merge)
 gcmd=[str(bins/'check_absolute_two_snp_genotype_dev'),'--csi']+prefix+[str(gz)]+args+[str(dest)];r=run(gcmd,'final-'+label,True);assert r.returncode==0,r.stderr;assert 'full reference audits: 1' in r.stderr
 u,v=rows(dest),rows(out/('Broad-'+label+'.vcf'));assert len(u)==len(v)==2;assert list(map(fields,u))==list(map(fields,v)),('final',u,v)
 _,qf=query(dest)
 for cmd,t in [(cmd,merge),(gcmd,dest)]:
  h=sha(t);r=run(cmd,'existing-'+t.name,True);assert r.returncode!=0 and sha(t)==h
 return {'order':order,'merge_rows_exact':len(x),'final_all_fields':len(u),'final_literal_equal':u==v,'merge_CSI':qm,'final_CSI':qf,'audits_each':1}
with concurrent.futures.ThreadPoolExecutor(max_workers=2) as pool:results=list(pool.map(positive,[('TWO','REF'),('REF','TWO')]))
# Late semantic alteration must fail replay, even with a freshly consistent CSI.
merge=out/'TWO-REF.g.vcf';changed=out/'changed.g.vcf';lines=merge.read_text().splitlines();i=next(i for i,l in reversed(list(enumerate(lines))) if not l.startswith('#') and l.split('\t')[4]!='<NON_REF>');v=lines[i].split('\t');parts_v=v[-1].split(':');k=v[8].split(':').index('PL');pl=parts_v[k].split(',');pl[0]=str(int(pl[0])+1);parts_v[k]=','.join(pl);v[-1]=':'.join(parts_v);lines[i]='\t'.join(v);changed.write_text('\n'.join(lines)+'\n');bad,_=query(changed)
trunc=out/'truncated.g.vcf.gz';trunc.write_bytes((out/'TWO-REF.g.vcf.gz').read_bytes()[:-28]);shutil.copyfile(str(out/'TWO-REF.g.vcf.gz')+'.csi',str(trunc)+'.csi')
mismatch=out/'mismatch.g.vcf.gz';shutil.copyfile(out/'TWO-REF.g.vcf.gz',mismatch);shutil.copyfile(out/'TWO-REF.vcf.gz.csi',str(mismatch)+'.csi')
neg={}
for label,path in [('late-PL',bad),('missing-EOF',trunc),('wrong-CSI',mismatch)]:
 dest=out/(label+'.must-not-exist');cmd=[str(bins/'check_absolute_two_snp_genotype_dev'),'--csi']+prefix+[str(path)]+parts['TWO']+parts['REF']+[str(dest)];r=run(cmd,label,True);assert r.returncode!=0 and not dest.exists();neg[label]=r.stderr.strip()
report={'results':results,'negatives':neg,'default_CLI_changed':False,'CSI':'external HTSlib; layout association not content identity','oracle':'locked original-BAM Broad Caller, fresh two-order Combine/Genotype','Rust_input':'own persisted Caller and merged bytes, input-bound replay'}
(out/'results.json').write_text(json.dumps(report,indent=2)+'\n');(out/'commands.json').write_text(json.dumps(commands,indent=2)+'\n');print(json.dumps(report))
