#!/usr/bin/env python3
"""Whole diagnostic gVCF rows versus original; no Rust publisher or joint entry."""
import argparse,collections,concurrent.futures,hashlib,json,pathlib,subprocess
import pysam
R=pathlib.Path(__file__).resolve().parents[1];p=argparse.ArgumentParser();p.add_argument('--baseline',required=True,type=pathlib.Path);p.add_argument('--cohort',required=True,type=pathlib.Path);p.add_argument('--out',required=True,type=pathlib.Path);a=p.parse_args();O=a.out.resolve();O.mkdir(parents=True,exist_ok=False);B=a.baseline.resolve();ref=a.cohort.resolve()/'n3_c2/ref.fa';genome=''.join(s for s in ref.read_text().splitlines() if not s.startswith('>'));J=R/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar';pin=json.loads((R/'docs/upstream-lock.json').read_text())['local_jar_sha256'];assert hashlib.sha256(J.read_bytes()).hexdigest()==pin;EX=R/'target/debug/examples/paired_annotation_dev';IV='chr1:301-750';checks=[];guards=[];cohorts=[]
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def rows(p):return [s for s in p.read_text().splitlines() if not s.startswith('#')]
def run(cmd,rust=False):return subprocess.run(list(map(str,cmd)),env={'PATH':''} if rust else None,capture_output=True,text=True,timeout=180)
def java(tool,*args):
 q=run(['java','-XX:-UsePerfData','-Xmx512m','-jar',J,tool,'-R',ref,*args]);assert q.returncode==0,(tool,q.stderr[-1200:])
def inspect(label,bam,gvcf):
 before=sha(bam);q=run([EX,bam,ref,IV],True);assert sha(bam)==before;actual=q.stdout.splitlines();expected=rows(gvcf)
 report={'case':label,'bam_sha256':before,'original_sha256':sha(gvcf),'exit':q.returncode,'original_rows':expected,'rust_rows':actual,'whole_rows_match':q.returncode==0 and actual==expected,'error':q.stderr.strip()}
 if q.returncode==0:
  v=next(s.split('\t') for s in actual if '<NON_REF>'!=s.split('\t')[4]);report['info']=dict(x.split('=') for x in v[7].split(';'));report['format']=dict(zip(v[8].split(':'),v[9].split(':')))
 checks.append(report);print(label,report['whole_rows_match'],q.stderr.strip(),flush=True)
meta=json.loads((B/'results.json').read_text())
for c in meta['reports']:
 for s in c['samples'][:2]:
  b=B/c['case']/(s['sample']+'.bam');g=B/c['case']/(s['sample']+'.original.g.vcf');assert sha(b)==s['bam_sha256'] and sha(g)==s['original_gvcf_sha256'];inspect(c['case']+'/'+s['sample'],b,g)
def make(path,sample,case):
 n,alt={'Z':(28,12),'M':(30,18),'H':(5,0)}[sample] if case=='correlated-left' else {'Z':(24,10),'M':(24,14),'H':(4,0)}[sample]
 h={'HD':{'VN':'1.6','SO':'coordinate'},'SQ':[{'SN':'chr1','LN':len(genome)}],'RG':[{'ID':x,'SM':sample,'PL':'ILLUMINA'} for x in (['r','s'] if case=='alias-groups' else ['r'])]};records=[]
 for i in range(n):
  altread=i<alt;shift=-4 if altread else 0
  spans=[(360+shift,510+shift),(550,700)] if case=='correlated-left' or i%2==0 else [(310,460),(480+shift,630+shift)]
  for side,(start,end) in enumerate(spans):
   x=pysam.AlignedSegment();x.query_name=f'fragment{i//2 if case=="alias-groups" else i:03}';x.flag=(99 if i%2==0 else 163) if side==0 else (147 if i%2==0 else 83);x.reference_id=0;x.reference_start=start;x.mapping_quality=(60 if altread else 45) if sample!='M' else (42 if altread else 58);x.cigartuples=[(0,end-start)];x.next_reference_id=0;x.next_reference_start=spans[1-side][0];x.template_length=(spans[1][1]-spans[0][0])*(1 if side==0 else -1);seq=list(genome[start:end]);hit=start<=499<end
   if altread and hit:seq[499-start]='A'
   x.query_sequence=''.join(seq);x.query_qualities=[(32 if altread else 24) if sample!='M' else (26 if altread else 38)]*(end-start);x.set_tag('RG','s' if case=='alias-groups' and i%2 else 'r');x.set_tag('MC',f'{spans[1-side][1]-spans[1-side][0]}M');x.set_tag('NM',int(altread and hit));records.append(x)
 records.sort(key=lambda r:(r.reference_start,r.query_name,r.flag,r.get_tag('RG')))
 with pysam.AlignmentFile(str(path),'wb',header=h) as out:
  for r in records:out.write(r)
 pysam.index(str(path));return {'sample':sample,'fragments':n,'records':2*n,'alt_fragments':alt,'bam_sha256':sha(path)}
for case in ['correlated-left','mixed-strand','alias-groups']:
 d=O/case;d.mkdir();names=['Z','M','H'];bs=[d/(n+'.bam') for n in names];gs=[d/(n+'.original.g.vcf') for n in names];inputs=[make(b,n,case) for b,n in zip(bs,names)]
 with concurrent.futures.ThreadPoolExecutor(max_workers=2) as pool:list(pool.map(lambda i:java('HaplotypeCaller','-I',bs[i],'-L',IV,'-ERC','GVCF','-O',gs[i]),range(3)))
 for i in range(2):inspect(case+'/'+names[i],bs[i],gs[i])
 downstream=[]
 for order in [(0,1,2),(2,1,0)]:
  tag=''.join(map(str,order));merged=d/(tag+'.original.merged.g.vcf');final=d/(tag+'.original.final.vcf');args=[]
  for i in order:args.extend(['-V',gs[i]])
  java('CombineGVCFs',*args,'-O',merged);java('GenotypeGVCFs','-V',merged,'-O',final);downstream.append({'order':order,'merged_rows':rows(merged),'final_rows':rows(final)})
 assert downstream[0]['merged_rows']==downstream[1]['merged_rows'] and downstream[0]['final_rows']==downstream[1]['final_rows']
 cohorts.append({'case':case,'inputs':inputs,'original_reference_rows':rows(gs[2]),'original_downstream':downstream})
 (O/'results.json').write_text(json.dumps({'jar_sha256':pin,'checks':checks,'original_cohorts':cohorts,'rust_joint_open':False},indent=2)+'\n')
for bad in sorted((B/'negative').glob('*.bam')):
 q=run([EX,bad,ref,IV],True);assert q.returncode==2 and not q.stdout;guards.append({'case':bad.stem,'error':q.stderr.strip()})
# Variant in the nominal reference-only mate must not be silently ignored.
bad=O/'unexpected-mate-variant.bam'
with pysam.AlignmentFile(str(B/'left-q20/Z.bam'),'rb') as src:
 rs=list(src);header=src.header
for r in rs:
 if r.reference_start==550:
  seq=list(r.query_sequence);seq[70]=next(x for x in 'ACGT' if x!=seq[70]);qs=r.query_qualities;r.query_sequence=''.join(seq);r.query_qualities=qs;r.set_tag('NM',1)
with pysam.AlignmentFile(str(bad),'wb',header=header) as dst:
 for r in rs:dst.write(r)
q=run([EX,bad,ref,IV],True);assert q.returncode==2 and not q.stdout;guards.append({'case':'unmodeled-mate-variant','error':q.stderr.strip()})
result={'jar_sha256':pin,'checks':checks,'original_cohorts':cohorts,'guards':guards,'rust_joint_open':False};(O/'results.json').write_text(json.dumps(result,indent=2)+'\n');print('matched',sum(x['whole_rows_match'] for x in checks),'of',len(checks),'guards',len(guards))
