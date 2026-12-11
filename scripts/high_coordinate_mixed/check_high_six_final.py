"""Persisted six-ploid SNP/diploid reference merge -> independent finalization."""
import argparse,concurrent.futures,hashlib,json,os,shutil,subprocess
from pathlib import Path
import pysam
p=argparse.ArgumentParser()
for n in ('baseline','pair','pair-oracle','six-caller','reference-product','jar','binary','output'):p.add_argument('--'+n,type=Path,required=True)
p.add_argument('--reference-ploidy',type=int,choices=[2,6],default=2)
a=p.parse_args();base=a.baseline.resolve();pair=a.pair.resolve();po=a.pair_oracle.resolve();six=a.six_caller.resolve();binary=a.binary.resolve();out=a.output.resolve();out.mkdir(exist_ok=False);oracle=out
sha=lambda p:hashlib.file_digest(p.open('rb'),'sha256').hexdigest()
for root,m in [(base,'input-sha256.json'),(po,'sha256.json'),(pair,'sha256.json'),(six,'sha256.json')]:
 for n,h in json.loads((root/m).read_text()).items():assert sha(root/n)==h
assert sha(a.jar)=='882e180707e0e6887885853fc486fa54098620fe9a80bdcdaaa655c7e3861365'
commands=[]
# The prior locked oracle was independently called/combined from the raw BAMs.
# Only Broad's own merged files enter the independent Broad finalization.
for order in ['AR','RA']:
 c=['java','-Xmx512m','-jar',str(a.jar.resolve()),'GenotypeGVCFs','-R',str(base/'ref.fa'),'-V',str(pair/('Broad-'+order+'.g.vcf')),'-O',str(out/(order+'.vcf')),'-OVI','false']
 commands.append(c);r=subprocess.run(c,capture_output=True,text=True);(out/('Broad-'+order+'.log')).write_text(r.stdout+r.stderr);assert r.returncode==0,r.stderr
parts={'A':['snp',str(base/'A.bam'),str(six/'rust.g.vcf')],'R':['reference',str(po/'R.bam'),str(a.reference_product.resolve())]}
def cmd(order,merged,target,csi=True,start='536871812'):
 return [str(binary)]+(['--csi'] if csi else [])+[str(base/'ref.fa'),'artificialHigh',start,'536872312',str(merged)]+sum([parts[n] for n in order],[])+[str(target)]
def run(c,label):
 commands.append(c);t=Path('/usr/bin/time');wrapped=[str(t),'-v','-o',str(out/(label+'.resources'))]+c if t.exists() else c
 r=subprocess.run(wrapped,capture_output=True,text=True,env=os.environ|{'PATH':''});(out/(label+'.log')).write_text(r.stdout+r.stderr);return r
rows=lambda p:[l for l in p.read_text().splitlines() if not l.startswith('#')]
def fields(row):
 f=row.split('\t');f[7]=dict(x.split('=',1) for x in f[7].split(';'));return f
results=[];queries={}
def positive(item):
 label,order,csi=item;target=out/('rust-'+label+'.vcf');merged=pair/(order+('.g.vcf.gz' if csi else '.g.vcf'))
 r=run(cmd(order,merged,target,csi),label);assert r.returncode==0,r.stderr
 x,y=rows(target),rows(oracle/(order+'.vcf'));assert len(x)==len(y)==1;assert list(map(fields,x))==list(map(fields,y));assert 'full reference audits: 1' in r.stderr
 with pysam.VariantFile(str(target)) as f:assert len(list(f))==1
 gz=out/('rust-'+label+'.vcf.gz');pysam.tabix_compress(str(target),str(gz));pysam.tabix_index(str(gz),preset='vcf',csi=True)
 q=[]
 with pysam.VariantFile(str(gz)) as f:
  for pos in [536871811,536871812,536872080,536872081,536872082,536872312,536872313]:
   actual=[str(v).strip() for v in f.fetch('artificialHigh',pos-1,pos)]
   with pysam.VariantFile(str(target)) as scan:expected=[str(v).strip() for v in scan if v.start<pos and v.stop>=pos]
   assert actual==expected;q.append([pos,len(actual)])
 h=sha(target);r=run(cmd(order,merged,target,csi),label+'-existing');assert r.returncode!=0 and sha(target)==h
 return {'case':label,'all_fields_exact':True,'literal_row_equal':x==y,'reference_audits':1,'external_HTSlib_CSI_queries':q}
with concurrent.futures.ThreadPoolExecutor(max_workers=2) as pool:results=list(pool.map(positive,[('AR','AR',True),('RA','RA',True),('plain','AR',False)]))
# Semantic corruption with a freshly valid external index must still fail replay.
lines=(pair/'AR.g.vcf').read_text().splitlines();i=next(i for i,l in enumerate(lines) if not l.startswith('#') and l.split('\t')[1]=='536872081');f=lines[i].split('\t');v=f[9].split(':');k=f[8].split(':').index('PL');pl=v[k].split(',');pl[0]=str(int(pl[0])+1);v[k]=','.join(pl);f[9]=':'.join(v);lines[i]='\t'.join(f)
text=out/'changed.g.vcf';text.write_text('\n'.join(lines)+'\n');bad=out/'changed.g.vcf.gz';pysam.tabix_compress(str(text),str(bad));pysam.tabix_index(str(bad),preset='vcf',csi=True)
# Structurally legal unrelated-contig CSI, not a malformed-index-only test.
placeholder=out/'placeholder.vcf';placeholder.write_text('##fileformat=VCFv4.2\n##contig=<ID=placeholder,length=100>\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\nplaceholder\t1\t.\tA\tC\t.\t.\t.\n');pgz=out/'placeholder.vcf.gz';pysam.tabix_compress(str(placeholder),str(pgz));pysam.tabix_index(str(pgz),preset='vcf',csi=True)
mismatch=out/'mismatch.g.vcf.gz';shutil.copyfile(pair/'AR.g.vcf.gz',mismatch);shutil.copyfile(str(pgz)+'.csi',str(mismatch)+'.csi')
trunc=out/'truncated.g.vcf.gz';trunc.write_bytes((pair/'AR.g.vcf.gz').read_bytes()[:-28]);shutil.copyfile(str(pair/'AR.g.vcf.gz')+'.csi',str(trunc)+'.csi')
def negative(item):
 label,merged,start=item;dest=out/(label+'-result.vcf');r=run(cmd('AR',merged,dest,start=start),label);assert r.returncode!=0 and not dest.exists();return label,r.stderr.strip()
with concurrent.futures.ThreadPoolExecutor(max_workers=2) as pool:neg=dict(pool.map(negative,[('changed-PL',bad,'536871812'),('wrong-window',pair/'AR.g.vcf.gz','536871813'),('mismatched-CSI',mismatch,'536871812'),('missing-EOF',trunc,'536871812')] ))
report={'cases':results,'negatives':neg,'INFO_difference':'key order only','native_output':'plain VCF only','compressed_input':'BGZF + explicit CSI association/full EOF checked','output_CSI':'external HTSlib 1.21, not native publisher','default_CLI_changed':False,'scope':f'one balanced six-ploid SNP plus covered {a.reference_ploidy}-ploid reference','oracle_Caller_Combine':'locked actual Broad raw-BAM runs from previous merge stage'}
(out/'sha256.json').write_text(json.dumps({p.name:sha(p) for p in out.glob('*.vcf')},indent=2)+'\n');(out/'results.json').write_text(json.dumps(report,indent=2)+'\n');(out/'commands.json').write_text(json.dumps(commands,indent=2)+'\n');print(json.dumps(report))
