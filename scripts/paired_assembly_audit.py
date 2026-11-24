#!/usr/bin/env python3
"""Shared assembly/matrix identity acceptance and exact first paired blocker."""
import argparse,pathlib,subprocess,json,hashlib,re
import pysam
R=pathlib.Path(__file__).resolve().parents[1];p=argparse.ArgumentParser();p.add_argument('--recovered',action='store_true');p.add_argument('--prepared',type=pathlib.Path,required=True);p.add_argument('--cohort',type=pathlib.Path,required=True);p.add_argument('--out',type=pathlib.Path,required=True);a=p.parse_args();F=a.prepared.resolve();O=a.out.resolve();O.mkdir(parents=True,exist_ok=False);ref=a.cohort.resolve()/'n3_c2/ref.fa';EX=R/'target/debug/examples/paired_assembly_dev';CALL=R/'target/debug/examples/rust_joint_dev';J=R/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar';m=json.loads((F/'results.json').read_text());reports=[];guards=[]
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
assert sha(J)==m['jar_sha256']
def rows(p):return [x for x in p.read_text().splitlines() if not x.startswith('#')]
def run(bam):return subprocess.run(list(map(str,[EX,bam,ref,'chr1:301-750'])),env={'PATH':''},capture_output=True,text=True,timeout=180)
def inspect(bam,expected):
 before=sha(bam);q=run(bam);assert sha(bam)==before
 if q.returncode:
  assert q.returncode==2 and not q.stdout;return {'exit':2,'error':q.stderr.strip(),'bam_sha256':before}
 lines=[x.split('\t') for x in q.stdout.splitlines()];event=next(x for x in lines if x[0]=='EVENT');assert event[1:]==['500','T','A']
 with pysam.AlignmentFile(str(bam),'rb') as f:raw={(r.get_tag('RG').encode().hex(),r.query_name.encode().hex(),str(1 if r.is_read1 else 2)):r for r in f}
 cols=[x for x in lines if x[0]=='COLUMN'];reads=[x for x in lines if x[0]=='READ'];assert len(reads)==len(cols)
 seen=set()
 for i,(c,d) in enumerate(zip(cols,reads)):
  key=tuple(c[3:6]);assert int(c[1])==i and c[2]==str(bam.resolve()).encode().hex() and key in raw and key not in seen;seen.add(key);assert d[2]=='/'.join(key)
  r=raw[key];start=int(d[3])-1;seq=d[5];assert r.query_sequence[start-r.reference_start:start-r.reference_start+len(seq)]==seq
  assert list(map(int,d[6].split(',')))==list(r.query_qualities[start-r.reference_start:start-r.reference_start+len(seq)])
  assert int(c[6])==int(start<=499<start+len(seq));assert all(float(x)<=0 for x in c[7:9])
 alln=next(x for x in lines if x[0]=='NONREF_ALL');covered=next(x for x in lines if x[0]=='NONREF_COVERED')
 original=next(x.split('\t') for x in rows(expected) if 'SB' in x);fields=dict(zip(original[8].split(':'),original[9].split(':')))
 compared={'GT':fields['GT']=='0/1','PL_all':alln[2]==fields['PL'],'PL_covered':covered[2]==fields['PL'],'GQ':min(int(alln[3]),99)==int(fields['GQ']),'AD':alln[4]==fields['AD'],'DP_covered':int(covered[1])==int(fields['DP'])};assert all(compared.values()),compared
 attached=[x[2] for x in lines if x[0]=='ATTACH'];outside=[x[2] for x in lines if x[0]=='OUTSIDE'];assert set(outside)<=set(attached) and not set(outside)&set('/'.join(k) for k in seen)
 assert any(k not in seen for k in raw),'a reference-only mate must remain outside site evidence'
 trace=O/(bam.parent.name+'-'+bam.stem+'.trace');trace.write_text(q.stdout)
 return {'exit':0,'bam_sha256':before,'columns':cols,'prepared_reads':reads,'attached':attached,'outside':outside,'window':[x for x in lines if x[0]=='WINDOW'],'event':event,'nonref_all':alln,'nonref_covered':covered,'original_format':fields,'compared_fields':compared,'trace_sha256':sha(trace)}
for case in m['reports']:
 for s in case['samples'][:2]:
  bam=F/case['case']/(s['sample']+'.bam');original=F/case['case']/(s['sample']+'.original.g.vcf');assert sha(bam)==s['bam_sha256'] and sha(original)==s['original_gvcf_sha256'];r=inspect(bam,original)
  if not a.recovered and case['case'] in ['left-q20','left-mixed']:assert r['exit']==2 and 'candidates=1 raw_events=0' in r['error']
  else:assert r['exit']==0
  reports.append({'case':case['case'],'sample':s['sample'],**r});print(case['case'],s['sample'],r['exit'],flush=True)
# Independent original assembly witness; untouched BAM and flags.
bam=F/'left-q20/Z.bam';original=O/'left.original.g.vcf';av=O/'assembly.vcf';cmd=['java','-XX:-UsePerfData','-Xmx512m','-jar',J,'HaplotypeCaller','-R',ref,'-I',bam,'-L','chr1:301-750','-ERC','GVCF','--debug-assembly-variants-out',av,'-O',original];q=subprocess.run(list(map(str,cmd)),capture_output=True,text=True,timeout=180);assert q.returncode==0,q.stderr[-1500:];assert rows(original)==rows(F/'left-q20/Z.original.g.vcf');assert any(x.split('\t')[1:2]==['500'] for x in rows(av))
# Extend only the synthetic left mate tail; retain original flags/QNAME/mate metadata.
# These controls are new labeled inputs, never a workaround on a caller input.
controls=[];genome=''.join(x for x in ref.read_text().splitlines() if not x.startswith('>'))
for extra in [4,5]:
 d=O/f'tail-plus-{extra}';d.mkdir();out=d/'Z.bam'
 with pysam.AlignmentFile(str(bam),'rb') as src:
  rs=list(src);h=src.header
  for r in rs:
   if r.reference_start==360:
    oldq=list(r.query_qualities);r.query_sequence=r.query_sequence+genome[r.reference_end:r.reference_end+extra];r.cigartuples=[(0,150+extra)];r.query_qualities=oldq+[20]*extra
   else:r.set_tag('MC',str(150+extra)+'M')
 with pysam.AlignmentFile(str(out),'wb',header=h) as dst:
  for r in rs:dst.write(r)
 pysam.index(str(out));g=d/'original.g.vcf';q=subprocess.run(list(map(str,['java','-XX:-UsePerfData','-Xmx512m','-jar',J,'HaplotypeCaller','-R',ref,'-I',out,'-L','chr1:301-750','-ERC','GVCF','-O',g])),capture_output=True,text=True,timeout=180);assert q.returncode==0,q.stderr[-1000:]
 result=inspect(out,g);controls.append({'extra_reference_tail_bases':extra,'original_rows':rows(g),'result':result});print('tail',extra,result['exit'],flush=True)
for name in ['overlap','orphan','mate-position','tlen','first-both','not-proper','outside-interval']:
 q=run(F/'negative'/(name+'.bam'));assert q.returncode==2 and not q.stdout;guards.append({'case':name,'error':q.stderr.strip()})
for case in m['reports']:
 d=F/case['case'];bams=[d/(s+'.bam') for s in ['Z','M','H']]
 for existing in [False,True]:
  dest=O/f'{case["case"]}-{existing}.vcf'
  if existing:dest.write_text('preserve\n')
  before=dest.read_bytes() if existing else None;q=subprocess.run(list(map(str,[CALL,'bam',ref,dest,'chr1:301-750','--contributors',2,*bams])),env={'PATH':''},capture_output=True,text=True);assert q.returncode==2 and not q.stdout and (dest.read_bytes()==before if existing else not dest.exists());guards.append({'case':case['case']+f'-closed-{existing}','error':q.stderr.strip()})
(O/'results.json').write_text(json.dumps({'jar_sha256':m['jar_sha256'],'cases':reports,'original_assembly_rows':rows(av),'tail_controls':controls,'guards':guards,'recovered_mode':a.recovered,'paired_gvcf_and_joint_open':False},indent=2)+'\n');print('finished',len(reports),'baseline samples',len(controls),'tail controls',len(guards),'guards')
