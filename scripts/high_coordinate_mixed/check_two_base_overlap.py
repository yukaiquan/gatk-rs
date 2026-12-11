"""Replay-bound 2D/terminal SNP pair, Broad comparison only; plain output."""
import argparse,hashlib,json,os,subprocess,time
from pathlib import Path
import pysam
p=argparse.ArgumentParser(description=__doc__)
for n in ('fixture','deletion','caller','baseline','bin-dir','output'):p.add_argument('--'+n,type=Path,required=True)
a=p.parse_args();o=a.output.resolve();o.mkdir(exist_ok=False);f=a.fixture.resolve();d=a.deletion.resolve();ca=a.caller.resolve();b=a.baseline.resolve();bins=a.bin_dir.resolve();ref=f/'ref.fa';report={'orders':{},'stages':{},'public_CLI_changed':False};commands={};started=time.monotonic()
def sha(p):
 with p.open('rb') as h:return hashlib.file_digest(h,'sha256').hexdigest()
r=json.loads((b/'results.json').read_text());assert r['Caller_equal'] and sha(ref)==r['reference_sha256'];assert sha(d/'DELETE2.bam')==r['deletion_bam_sha256'];assert sha(ca/'DELETE2.rust.g.vcf')==r['deletion_Caller_sha256']
for n,h in r['hashes'].items():assert sha(b/n)==h,n
products={'DELETE2':['deletion',str(d/'DELETE2.bam'),str(ca/'DELETE2.rust.g.vcf')],'SPAN2':['snp',str(b/'SPAN2.bam'),str(b/'SPAN2.rust.g.vcf')]};start,end=r['region'].split(':')[1].split('-')
rows=lambda p:[x for x in p.read_text().splitlines() if not x.startswith('#')]
def fields(row):
 c=row.split('\t');c[7]=';'.join(sorted(c[7].split(';')));return c
def save():
 report['seconds']=time.monotonic()-started;(o/'results.json').write_text(json.dumps(report,indent=2)+'\n');(o/'commands.json').write_text(json.dumps(commands,indent=2)+'\n')
def run(label,c):
 commands[label]=c;t=time.monotonic();q=subprocess.run(c,capture_output=True,text=True,env=os.environ|{'PATH':''});report['stages'][label]={'returncode':q.returncode,'seconds':time.monotonic()-t};(o/(label+'.log')).write_text(q.stdout+q.stderr);save();return q
for order in [('DELETE2','SPAN2'),('SPAN2','DELETE2')]:
 label='-'.join(order);prefix=[str(ref),r['contig'],start,end]+sum([products[s] for s in order],[]);merged=o/(label+'.g.vcf');final=o/(label+'.vcf')
 for stage,exe,args,target,oracle in [('merge','check_absolute_six_overlap_merge_dev',prefix+[str(merged)],merged,b/(label+'.broad.g.vcf')),('final','check_absolute_six_overlap_final_dev',prefix+[str(merged),str(final)],final,b/(label+'.broad.vcf'))]:
  c=[str(bins/exe)]+args;q=run(label+'-'+stage,c)
  if q.returncode:
   assert not target.exists();report['first_failure']={'order':label,'stage':stage,'error':q.stderr.strip()};save();raise RuntimeError('stage rejected; inspect evidence')
  x,y=rows(target),rows(oracle);xx,yy=(x,y) if stage=='merge' else (list(map(fields,x)),list(map(fields,y)))
  if xx!=yy:
   ix=next((j for j,(v,w) in enumerate(zip(xx,yy)) if v!=w),min(len(xx),len(yy)));report['first_difference']={'stage':stage,'row':ix,'Rust':x[ix:ix+1],'Broad':y[ix:ix+1]};save();raise RuntimeError('first field difference')
  with pysam.VariantFile(str(target)) as rh, pysam.VariantFile(str(oracle)) as bh:
   assert tuple(rh.header.samples)==tuple(bh.header.samples), 'sample binding/order'
   assert [(k,v.length) for k,v in rh.header.contigs.items()]==[(k,v.length) for k,v in bh.header.contigs.items()], 'reference dictionary'
   for k,v in rh.header.formats.items():
    assert k in bh.header.formats and (v.number,v.type)==(bh.header.formats[k].number,bh.header.formats[k].type), k
  assert q.stderr.strip()=='full reference audits: 1'
  before=sha(target);qq=run(label+'-'+stage+'-existing',c);assert qq.returncode!=0 and sha(target)==before
 with pysam.VariantFile(str(merged)) as h:mr=list(h)
 with pysam.VariantFile(str(final)) as h:fr=list(h)
 anchor=r['anchor'];first=next(x for x in mr if x.pos==anchor+1);second=next(x for x in mr if x.pos==anchor+2)
 assert first.alts==('*','<NON_REF>') and second.alts[1:]==('*','<NON_REF>')
 assert all(len(x['PL'])==84 for x in second.samples.values())
 assert len(fr)==2 and [x.pos for x in fr]==[anchor,anchor+2] and fr[1].alts[1:] == ('*',)
 report['orders'][label]={'merged_rows':len(mr),'final_rows':len(fr),'all_fields_equal':True,'merged_event_rows':[x for x in rows(merged) if x.split('\t')[4]!='<NON_REF>'],'final_data_rows':rows(final),'first_deleted_base_only_intermediate':True,'overlap_PL_width':84,'sha256':{'merge':sha(merged),'final':sha(final)}};save()
neg={};label='DELETE2-SPAN2'
for name,stage,index,source,transform in [('source','merge',10,b/'SPAN2.rust.g.vcf',lambda s:s.replace('gatk-rust-absolute-hexaploid-snp-development-v1','unknown')),('late-merge','final',-2,o/(label+'.g.vcf'),lambda s:s[:-40])]:
 bad=o/(name+'.input');original=source.read_text();changed=transform(original);assert original!=changed;bad.write_text(changed);c=commands[label+'-'+stage].copy();c[index]=str(bad);c[-1]=str(o/(name+'.absent'));q=run(name,c);assert q.returncode!=0 and not Path(c[-1]).exists();neg[name]=q.stderr.strip()
c=commands[label+'-merge'].copy();c[6]=str(ca/'unsupported-3D.bam');c[-1]=str(o/'3D.absent');q=run('3D',c);assert q.returncode!=0 and not Path(c[-1]).exists();neg['3D']=q.stderr.strip()
report.update({'negative':neg,'complete':True,'transport':'plain','Broad_runtime_input':False});save();print(json.dumps(report))
