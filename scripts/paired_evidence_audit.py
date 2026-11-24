#!/usr/bin/env python3
"""Immutable paired identity/site/reference component acceptance, not variant calling."""
import argparse,pathlib,json,subprocess,hashlib,shutil
import pysam
R=pathlib.Path(__file__).resolve().parents[1];p=argparse.ArgumentParser();p.add_argument('--prepared',type=pathlib.Path,required=True);p.add_argument('--cohort',type=pathlib.Path,required=True);p.add_argument('--out',type=pathlib.Path,required=True);a=p.parse_args();F=a.prepared.resolve();O=a.out.resolve();O.mkdir(parents=True,exist_ok=False);ref=a.cohort.resolve()/'n3_c2/ref.fa';EX=R/'target/debug/examples/paired_evidence_dev';CALL=R/'target/debug/examples/rust_joint_dev';checks=[];guards=[]
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def run(bam,site=500,mode='site'):return subprocess.run(list(map(str,[EX,bam,ref,301,750,site,mode])),env={'PATH':''},capture_output=True,text=True,timeout=120)
def parse(r):
 assert r.returncode==0,r.stderr
 lines=[x.split('\t') for x in r.stdout.splitlines()];return lines
manifest=json.loads((F/'results.json').read_text())
def expected_blocks(path):
 out=[]
 for line in path.read_text().splitlines():
  if line.startswith('#'):continue
  f=line.split('\t');v=dict(zip(f[8].split(':'),f[9].split(':')));info=dict(x.split('=',1) for x in f[7].split(';'));out.append(['BLOCK',f[1],info['END'],v['DP'],v['GQ'],v['MIN_DP'],v['PL']])
 return out
def verify(bam,site,mode,original=None):
 digest=sha(bam);rows=parse(run(bam,site,mode));assert sha(bam)==digest
 with pysam.AlignmentFile(str(bam),'rb') as src:reads=list(src)
 ids=[[str(bam.resolve()).encode().hex(),x.get_tag('RG').encode().hex(),x.query_name.encode().hex(),str(1 if x.is_read1 else 2)] for x in reads]
 assert [x[1:] for x in rows if x[0]=='IDENT']==ids and len({tuple(x) for x in ids})==len(reads)
 assert [x[1:] for x in rows if x[0]=='READ']==[[x.get_tag('RG').encode().hex(),x.query_name.encode().hex(),str(1 if x.is_read1 else 2),str(x.reference_start),str(x.flag),str(x.mapping_quality),str(x.next_reference_start),str(x.template_length)] for x in reads]
 selected=[x for x in reads if x.reference_start<=site-1<x.reference_end]
 obs=[[x.get_tag('RG').encode().hex(),x.query_name.encode().hex(),str(1 if x.is_read1 else 2),str(x.flag),x.query_sequence[site-1-x.reference_start],str(x.query_qualities[site-1-x.reference_start])] for x in selected]
 assert [x[1:] for x in rows if x[0]=='OBS']==obs
 assert rows[0]==['COUNTS',str(len(reads)),str(len(reads)//2),str(len(selected))]
 if original:assert [x for x in rows if x[0]=='BLOCK']==expected_blocks(original)
 checks.append({'bam':str(bam),'site':site,'mode':mode,'record_count':len(reads),'site_count':len(selected),'original_reference_blocks_exact':bool(original),'output':rows,'unchanged_bam_sha256':digest})
 return rows
for c in manifest['reports']:
 d=F/c['case']
 for s in c['samples']:
  bam=d/(s['sample']+'.bam');assert sha(bam)==s['bam_sha256']
  original=d/(s['sample']+'.original.g.vcf');assert sha(original)==s['original_gvcf_sha256']
  rows=verify(bam,500,'reference' if s['sample']=='H' else 'site',original if s['sample']=='H' else None)
  if s['sample']!='H':
   variant=next(x.split('\t') for x in s['original_gvcf_rows'] if 'SB' in x);v=dict(zip(variant[8].split(':'),variant[9].split(':')));obs=[x for x in rows if x[0]=='OBS'];assert len(obs)==int(v['DP']);ac=[sum(x[5]==b for x in obs) for b in [variant[3],variant[4].split(',')[0]]];assert ac==list(map(int,v['AD'].split(',')))[:2]
 # Boundary selection is half-open and cannot discard the other mate globally.
 for site in [301,510,511,520,521,550,551,700,701,750]:verify(d/'H.bam',site,'site')
# Same QNAME and mate end under different RG must not collide. Original checks reference blocks.
bam=F/'left-q20/H.bam';multi=O/'two-rg.bam'
with pysam.AlignmentFile(str(bam),'rb') as src:
 rs=list(src);h=src.header.to_dict();h['RG'].append({'ID':'other','SM':'H','PL':'ILLUMINA'});extra=[]
 for x in rs:
  if x.query_name=='fragment000':
   y=pysam.AlignedSegment.fromstring(x.to_string(),src.header);y.set_tag('RG','other');extra.append(y)
 rs+=extra;rs.sort(key=lambda x:(x.reference_start,x.query_name,x.get_tag('RG'),x.flag))
with pysam.AlignmentFile(str(multi),'wb',header=h) as dst:
 for x in rs:dst.write(x)
pysam.index(str(multi));J=R/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar';assert sha(J)==manifest['jar_sha256'];original=O/'two-rg.original.g.vcf';q=subprocess.run(list(map(str,['java','-XX:-UsePerfData','-Xmx512m','-jar',J,'HaplotypeCaller','-R',ref,'-I',multi,'-L','chr1:301-750','-ERC','GVCF','-O',original])),capture_output=True,text=True,timeout=180);assert q.returncode==0,q.stderr[-1000:];verify(multi,500,'reference',original)
copy=O/'other-source.bam';shutil.copyfile(bam,copy);first=verify(bam,500,'site');second=verify(copy,500,'site');assert {tuple(x[1:]) for x in first if x[0]=='IDENT'}.isdisjoint({tuple(x[1:]) for x in second if x[0]=='IDENT'})
def snap():return {str(p):sha(p) for p in O.rglob('*') if p.is_file()}
def reject(name,path,site=500,mode='site'):
 before=snap();r=run(path,site,mode);assert r.returncode==2 and not r.stdout and snap()==before,(name,r.returncode,r.stdout,r.stderr);guards.append({'case':name,'error':r.stderr.strip(),'no_partial_stdout':True})
for name in ['overlap','orphan','mate-position','tlen','first-both','not-proper','outside-interval']:reject(name,F/'negative'/(name+'.bam'))
for name in ['duplicate','split-rg','unknown-rg','low-quality','secondary']:
 bad=O/(name+'.bam')
 with pysam.AlignmentFile(str(bam),'rb') as src:
  rs=list(src);h=src.header.to_dict()
  if name=='duplicate':rs.insert(0,pysam.AlignedSegment.fromstring(rs[0].to_string(),src.header))
  elif name=='split-rg':h['RG'].append({'ID':'other','SM':'H','PL':'ILLUMINA'});rs[0].set_tag('RG','other')
  elif name=='unknown-rg':rs[0].set_tag('RG','unknown')
  elif name=='low-quality':qs=list(rs[0].query_qualities);qs[0]=19;rs[0].query_qualities=qs
  else:rs[0].flag|=256
 with pysam.AlignmentFile(str(bad),'wb',header=h) as dst:
  for x in rs:dst.write(x)
 reject(name,bad)
reject('outside-site',bam,751);reject('variant-not-reference',F/'left-q20/Z.bam',500,'reference')
# Production paired entry remains shut even though the independent component accepts.
for c in manifest['reports']:
 d=F/c['case'];out=O/(c['case']+'.vcf');q=subprocess.run(list(map(str,[CALL,'bam',ref,out,'chr1:301-750','--contributors',2,*[d/(s+'.bam') for s in ['Z','M','H']]])),env={'PATH':''},capture_output=True,text=True);assert q.returncode==2 and not q.stdout and not out.exists();guards.append({'case':c['case']+'-caller-still-closed','error':q.stderr.strip()})
(O/'results.json').write_text(json.dumps({'checks':checks,'guards':guards,'new_original_reference_rows':[x for x in original.read_text().splitlines() if not x.startswith('#')],'new_original_sha256':sha(original),'jar_sha256':manifest['jar_sha256']},indent=2)+'\n');print(len(checks),'component checks;',len(guards),'guards; no paired caller opened')
