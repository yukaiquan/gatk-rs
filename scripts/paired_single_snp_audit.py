#!/usr/bin/env python3
"""Authentic paired BAM oracle; current Rust must fail closed without flag rewriting."""
import argparse,pathlib,json,subprocess,hashlib,concurrent.futures
import pysam
R=pathlib.Path(__file__).resolve().parents[1];p=argparse.ArgumentParser();p.add_argument('--prepared',type=pathlib.Path,required=True);p.add_argument('--out',type=pathlib.Path,required=True);a=p.parse_args();F=a.prepared.resolve();O=a.out.resolve();O.mkdir(parents=True,exist_ok=False);J=R/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar';pin=json.loads((R/'docs/upstream-lock.json').read_text())['local_jar_sha256'];assert hashlib.sha256(J.read_bytes()).hexdigest()==pin
EX=R/'target/debug/examples/rust_joint_dev';SNP=R/'target/debug/examples/isolated_snp_gvcf_dev';IV='chr1:301-750';names=['Z','M','H'];ref=F/'n3_c2/ref.fa';genome=''.join(l for l in ref.read_text().splitlines() if not l.startswith('>'));guards=[]
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def rows(p):return [x for x in p.read_text().splitlines() if not x.startswith('#')]
def run(cmd,rust=False):return subprocess.run(list(map(str,cmd)),text=True,capture_output=True,env={'PATH':''} if rust else None,timeout=180)
def java(tool,*args):
 r=run(['java','-XX:-UsePerfData','-Xmx512m','-jar',J,tool,'-R',ref,*args]);assert r.returncode==0,(tool,r.stderr[-1500:])
def snapshot():return {str(p):sha(p) for p in O.rglob('*') if p.is_file()}
def reject(name,cmd):
 before=snapshot();r=run(cmd,True);assert r.returncode==2 and not r.stdout and snapshot()==before,(name,r.returncode,r.stderr);return {'case':name,'error':r.stderr.strip(),'exit':r.returncode,'unchanged_files':True}
def make(path,sample,spans,quality,overlap=False):
 i=names.index(sample);n=[30,26,3][i];alts=[12,16,0][i];h={'HD':{'VN':'1.6','SO':'coordinate'},'SQ':[{'SN':'chr1','LN':len(genome)}],'RG':[{'ID':'r','SM':sample,'PL':'ILLUMINA'}]};records=[];variant_reads=0;variant_fragments=0;flag_counts={}
 for k in range(n):
  has_alt=k<alts;one_spans=0
  # Alternate first/second identity while preserving physical FR orientation.
  first_left=k%2==0
  for side,(start,end) in enumerate(spans):
   x=pysam.AlignedSegment();x.query_name=f'fragment{k:03}';x.flag=(99 if first_left else 163) if side==0 else (147 if first_left else 83);x.reference_id=0;x.reference_start=start;x.mapping_quality=40 if i%2==0 else 60;x.cigartuples=[(0,end-start)];x.next_reference_id=0;x.next_reference_start=spans[1-side][0];x.template_length=(spans[1][1]-spans[0][0])*(1 if side==0 else -1);seq=list(genome[start:end])
   if start<=499<end:
    one_spans+=1
    if has_alt:seq[499-start]='ACGT'[('ACGT'.index(seq[499-start])+1)%4]
   x.query_sequence=''.join(seq);x.query_qualities=[quality if isinstance(quality,int) else 20+(start+j+k)%21 for j in range(end-start)];x.set_tag('RG','r');x.set_tag('MC',f'{spans[1-side][1]-spans[1-side][0]}M');x.set_tag('NM',int(has_alt and start<=499<end));records.append(x);flag_counts[str(x.flag)]=flag_counts.get(str(x.flag),0)+1
  variant_reads+=one_spans;variant_fragments+=one_spans>0
 records.sort(key=lambda r:(r.reference_start,r.query_name,r.flag));byname={}
 for x in records:byname.setdefault(x.query_name,[]).append(x)
 for pair in byname.values():
  assert len(pair)==2;left,right=sorted(pair,key=lambda r:r.reference_start);assert left.is_proper_pair and right.is_proper_pair and left.is_read1!=right.is_read1 and not left.is_reverse and right.is_reverse;assert left.next_reference_start==right.reference_start and right.next_reference_start==left.reference_start;assert left.template_length==-right.template_length==right.reference_end-left.reference_start
  assert (left.reference_end>right.reference_start)==overlap
 with pysam.AlignmentFile(str(path),'wb',header=h) as out:
  for x in records:out.write(x)
 pysam.index(str(path));return {'sample':sample,'records':len(records),'fragments':n,'records_covering_snp':variant_reads,'fragments_covering_snp':variant_fragments,'alt_fragments':alts,'flags':flag_counts,'spans_0based_half_open':spans,'quality':quality,'bam_sha256':sha(path)}
reports=[]
for case,spans,q in [('left-q20',[(360,510),(550,700)],20),('right-q40',[(310,460),(480,630)],40),('left-mixed',[(360,510),(550,700)],'20-40'),('adjacent-boundary',[(300,520),(520,750)],'20-40')]:
 d=O/case;d.mkdir();bams=[d/(n+'.bam') for n in names];original=[d/(n+'.original.g.vcf') for n in names];samples=[make(b,n,spans,q) for b,n in zip(bams,names)]
 with concurrent.futures.ThreadPoolExecutor(max_workers=2) as pool:list(pool.map(lambda i:java('HaplotypeCaller','-I',bams[i],'-L',IV,'-ERC','GVCF','-O',original[i]),range(3)))
 for i,n in enumerate(names):
  samples[i]['original_gvcf_rows']=rows(original[i]);samples[i]['original_gvcf_sha256']=sha(original[i]);samples[i]['rust_rejection']=reject(case+'-'+n,[SNP,bams[i],ref,IV,d/(n+'.rust.g.vcf')] if i<2 else [EX,'reference',ref,bams[i],IV,d/(n+'.rust.g.vcf')])
 for i in range(2):
  variant=[x.split('\t') for x in samples[i]['original_gvcf_rows'] if 'SB' in x];assert len(variant)==1
  fields=dict(zip(variant[0][8].split(':'),variant[0][9].split(':')))
  assert int(fields['DP'])==samples[i]['records_covering_snp']
  assert list(map(int,fields['AD'].split(',')))==[samples[i]['fragments']-samples[i]['alt_fragments'],samples[i]['alt_fragments'],0]
 comparison=[]
 for key,order in [('forward',[0,1,2]),('reverse',[2,1,0])]:
  m=d/(key+'.original.merge.vcf');j=d/(key+'.original.joint.vcf');java('CombineGVCFs',*[x for i in order for x in ['-V',original[i]]],'-O',m);java('GenotypeGVCFs','-V',m,'-O',j);comparison.append({'order':key,'merged_rows':rows(m),'final_rows':rows(j),'hashes':{str(p):sha(p) for p in [m,j]}})
 assert len(comparison[0]['final_rows'])==1
 assert comparison[0]['merged_rows']==comparison[1]['merged_rows'] and comparison[0]['final_rows']==comparison[1]['final_rows']
 for existing in [False,True]:
  dest=d/f'direct-{existing}.vcf'
  if existing:dest.write_text('preserve\n')
  guards.append(reject(case+f'-direct-{existing}',[EX,'bam',ref,dest,IV,'--contributors',2,*bams]))
 reports.append({'case':case,'samples':samples,'original_comparisons':comparison,'rust_status':'rejected before gVCF; no Rust merge/joint equivalence claimed'});print(case,'original complete; Rust safely refuses',flush=True)
 (O/'results.json').write_text(json.dumps({'jar_sha256':pin,'reports':reports,'guards':guards},indent=2)+'\n')
# These are negative shape fixtures, not proof of a Rust pair-validation implementation.
d=O/'negative';d.mkdir();bams=[O/'left-mixed'/(n+'.bam') for n in names]
overlap=d/'overlap.bam';make(overlap,'Z',[(360,550),(480,700)],'20-40',True)
neg=[('overlap',overlap)]
for kind in ['orphan','mate-position','tlen','first-both','not-proper','outside-interval']:
 path=d/(kind+'.bam')
 with pysam.AlignmentFile(str(bams[0]),'rb') as src:
  rs=list(src);header=src.header
 if kind=='orphan':rs=[x for x in rs if not (x.query_name=='fragment000' and x.is_read2)]
 elif kind=='mate-position':rs[0].next_reference_start+=1
 elif kind=='tlen':rs[0].template_length+=1
 elif kind=='first-both':
  for x in rs:
   if x.query_name=='fragment000':x.flag=(x.flag|64)&~128
 elif kind=='not-proper':rs[0].flag &= ~2
 else:
  for x in rs:
   if x.query_name=='fragment000':
    if x.reference_start==550:
     x.reference_start=740;x.query_sequence=genome[740:890];x.query_qualities=[30]*150
    else:x.next_reference_start=740
    x.template_length=530 if not x.is_reverse else -530
  rs.sort(key=lambda x:(x.reference_start,x.query_name,x.flag))
 with pysam.AlignmentFile(str(path),'wb',header=header) as dst:
  for x in rs:dst.write(x)
 neg.append((kind,path))
for kind,bad in neg:
 for existing in [False,True]:
  out=d/f'{kind}-{existing}.vcf'
  if existing:out.write_text('preserve\n')
  guards.append(reject(kind+f'-{existing}',[EX,'bam',ref,out,IV,'--contributors',2,bad,*bams[1:]]))
(O/'results.json').write_text(json.dumps({'jar_sha256':pin,'reports':reports,'guards':guards,'negative_note':'All paired input still fails initial admission; this does not establish semantic pair validation.'},indent=2)+'\n');print('complete',len(reports),'original families',len(guards),'direct guard checks',flush=True)
