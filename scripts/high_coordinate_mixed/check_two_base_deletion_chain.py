"""Caller-locked artificial 2D pair: independent Broad, Rust plain merge/final."""
import argparse,hashlib,json,os,subprocess,time
from pathlib import Path
import pysam
p=argparse.ArgumentParser(description=__doc__)
for n in ('fixture','deletion','caller','jar','bin-dir','output'):p.add_argument('--'+n,type=Path,required=True)
a=p.parse_args();o=a.output.resolve();o.mkdir(exist_ok=False);f=a.fixture.resolve();i=a.deletion.resolve();caller=a.caller.resolve();b=a.bin_dir.resolve();ref=f/'ref.fa';starttime=time.monotonic();commands={};report={'orders':{},'stages':{},'public_CLI_changed':False,'transport':'plain only'}
def sha(p):
 with p.open('rb') as h:return hashlib.file_digest(h,'sha256').hexdigest()
lock=json.loads((i/'results.json').read_text());flock=json.loads((f/'verified-results.json').read_text());cl=json.loads((caller/'results.json').read_text())
assert sha(ref)==lock['reference_sha256']
assert sha(i/'DELETE2.bam')==lock['hashes']['DELETE2.bam'] and sha(i/'DELETE2.bam.csi')==lock['hashes']['DELETE2.bam.csi']
assert sha(caller/'DELETE2.rust.g.vcf')==cl['sha256']
for n in ['MIGREF.bam','MIGREF.bam.csi']:assert sha(f/n)==flock['input_hashes'][n]
assert sha(f/'MIGREF.rust.g.vcf')==flock['product_hashes']['MIGREF.rust.g.vcf']
assert sha(a.jar)=='882e180707e0e6887885853fc486fa54098620fe9a80bdcdaaa655c7e3861365'
region=lock['region'];contig=lock['contig'];start,end=region.split(':')[1].split('-')
products={'DEL':['deletion',str(i/'DELETE2.bam'),str(caller/'DELETE2.rust.g.vcf')],'REF':['reference',str(f/'MIGREF.bam'),str(f/'MIGREF.rust.g.vcf')]}
rows=lambda p:[x for x in p.read_text().splitlines() if not x.startswith('#')]
def fields(row):
 c=row.split('\t');c[7]=';'.join(sorted(c[7].split(';')));return c

def save():
 report['seconds']=time.monotonic()-starttime;(o/'results.json').write_text(json.dumps(report,indent=2)+'\n');(o/'commands.json').write_text(json.dumps(commands,indent=2)+'\n')
def run(label,c,rust=False):
 commands[label]=c;t=time.monotonic();q=subprocess.run(c,capture_output=True,text=True,env=os.environ|({'PATH':''} if rust else {}));(o/(label+'.log')).write_text(q.stdout+q.stderr);report['stages'][label]={'returncode':q.returncode,'seconds':time.monotonic()-t};save();return q
java=['java','-Xmx512m','-jar',str(a.jar.resolve())]
for role,parts in products.items():
 target=o/(role+'.broad.g.vcf');q=run(role+'-Broad-Caller',java+['HaplotypeCaller','-R',str(ref),'-I',parts[1],'-L',region,'--sample-ploidy','6','-ERC','GVCF','-OVI','false','-O',str(target)]);assert q.returncode==0,q.stderr
 assert rows(target)==rows(Path(parts[2]));report[role+'_Caller_rows']=len(rows(target));save()
for order in [('DEL','REF'),('REF','DEL')]:
 label='-'.join(order);bmerged=o/(label+'.broad.g.vcf');bfinal=o/(label+'.broad.vcf')
 q=run(label+'-Broad-merge',java+['CombineGVCFs','-R',str(ref)]+sum([['-V',str(o/(s+'.broad.g.vcf'))] for s in order],[])+['-OVI','false','-O',str(bmerged)]);assert q.returncode==0,q.stderr
 q=run(label+'-Broad-final',java+['GenotypeGVCFs','-R',str(ref),'-V',str(bmerged),'-OVI','false','-O',str(bfinal)]);assert q.returncode==0,q.stderr
 merged=o/(label+'.rust.g.vcf');prefix=[str(ref),contig,start,end]+sum([products[s] for s in order],[])
 c=[str(b/'check_absolute_six_deletion_merge_dev')]+prefix+[str(merged)];q=run(label+'-Rust-merge',c,True)
 if q.returncode:
  assert not merged.exists();report['orders'][label]={'blocked':'merge','error':q.stderr.strip(),'no_output':True};save();continue
 x,y=rows(merged),rows(bmerged)
 if x!=y:
  report['orders'][label]={'blocked':'merge data','Rust':x,'Broad':y};save();continue
 final=o/(label+'.rust.vcf');c=[str(b/'check_absolute_six_deletion_final_dev')]+prefix+[str(merged),str(final)];q=run(label+'-Rust-final',c,True)
 if q.returncode:
  assert not final.exists();report['orders'][label]={'blocked':'final','error':q.stderr.strip(),'no_output':True};save();continue
 assert list(map(fields,rows(final)))==list(map(fields,rows(bfinal)))
 with pysam.VariantFile(str(merged)) as v:mr=list(v)
 with pysam.VariantFile(str(final)) as v:fr=list(v)
 assert len(fr)==1 and fr[0].stop==fr[0].pos+2 and '*' not in fr[0].alts
 anchor=fr[0].pos;nextbase=[r for r in mr if r.start<anchor+3 and r.stop>=anchor+3];assert nextbase and all(r.alts==('<NON_REF>',) for r in nextbase)
 shadows={str(pos):[str(r).strip() for r in mr if r.start<pos<=r.stop] for pos in [anchor+1,anchor+2]}
 assert all(any('*' in line.split('\t')[4].split(',') for line in rs) for rs in shadows.values())
 for stage,target in [('merge',merged),('final',final)]:
  old=sha(target);q=run(label+'-'+stage+'-existing',commands[label+'-Rust-'+stage],True);assert q.returncode!=0 and sha(target)==old
 report['orders'][label]={'all_fields_equal':True,'merged_rows':len(mr),'final_rows':len(fr),'anchor':anchor,'next_reference_rows':[str(r).strip() for r in nextbase],'final_data_rows':rows(final),'no_final_star':True,'merged_deleted_base_rows':shadows,'no_clobber':True};save()
if all(x.get('all_fields_equal',False) for x in report['orders'].values()):
 negative={}; label='DEL-REF'
 bad=o/'truncated-merge.g.vcf';bad.write_bytes((o/(label+'.rust.g.vcf')).read_bytes()[:-40])
 c=commands[label+'-Rust-final'].copy();c[-2]=str(bad);c[-1]=str(o/'bad-merge.vcf');q=run('bad-merge',c,True);assert q.returncode!=0 and not Path(c[-1]).exists();negative['truncated-merge']=q.stderr.strip()
 bad=o/'false-source.g.vcf';text=(caller/'DELETE2.rust.g.vcf').read_text();assert 'gatk-rust-absolute-six-deletion-development-v1' in text;bad.write_text(text.replace('gatk-rust-absolute-six-deletion-development-v1','unknown'))
 c=commands[label+'-Rust-merge'].copy();c[7]=str(bad);c[-1]=str(o/'bad-source.g.vcf');q=run('bad-source',c,True);assert q.returncode!=0 and not Path(c[-1]).exists();negative['false-source']=q.stderr.strip()
 wide=caller/'unsupported-3D.bam';assert wide.is_file()
 c=commands[label+'-Rust-merge'].copy();c[6]=str(wide);c[-1]=str(o/'bad-3D.g.vcf');q=run('bad-3D',c,True);assert q.returncode!=0 and not Path(c[-1]).exists();negative['3D']=q.stderr.strip()
 report['negative']=negative;save()
report['complete']=all(x.get('all_fields_equal',False) for x in report['orders'].values());report['hashes']={p.name:sha(p) for p in o.glob('*.vcf')};save();print(json.dumps(report));raise SystemExit(0 if report['complete'] else 1)
