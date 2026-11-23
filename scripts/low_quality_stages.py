#!/usr/bin/env python3
"""Pinned original stage observations, separated from complete caller admission."""
import pathlib,subprocess,json,random,hashlib
R=pathlib.Path(__file__).resolve().parents[1];W=R/'tests/work/low-quality-stages';W.mkdir(exist_ok=True);J=R/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar'
assert hashlib.sha256(J.read_bytes()).hexdigest()==json.loads((R/'docs/upstream-lock.json').read_text())['local_jar_sha256']
def run(args,payload=None):
 p=subprocess.run(list(map(str,args)),cwd=R,input=payload,text=True,capture_output=True,timeout=180);assert p.returncode==0,p.stderr;return p.stdout
run(['java','-XX:-UsePerfData','-m','jdk.compiler/com.sun.tools.javac.Main','-proc:none','-cp',J,'-d',W,*[R/'tests/oracles'/x for x in ['LowQualityStagesProbe.java','ActivityEvidenceProbe.java','CallerQualityProbe.java']]])
run([R/'scripts/cargo-local','build','--release','--locked','--example','activity_evidence','--example','caller_quality'])
def java(cls,payload):return run(['java','-XX:-UsePerfData','-cp',str(W)+':'+str(J),cls],payload).splitlines()
rng=random.Random(47116);ref=''.join(rng.choice('ACGT') for _ in range(100));seq=ref[10:74];rows=[];metadata=[]
for position,start in [('left',0),('internal',28),('right',59)]:
 for q in [9,10,11,17,18,19]:
  qs=[40]*64;qs[start:start+5]=[q]*5;label=f'{position}-Q{q}';rows.append('\t'.join([label,ref,seq,','.join(map(str,qs))]));metadata.append(dict(case=label,quality=q,position=position))
for n in [14,15,16]:rows.append('\t'.join([f'length-{n}',ref,ref[10:10+n],','.join(['40']*n)]));metadata.append(dict(case=f'length-{n}'))
# A length-16 sequence whose only existing reference k-mer starts at its final offset.
read=next(b for b in 'ACGT' if b!=ref[9])+ref[10:25];rows.append('\t'.join(['last-only-start',ref,read,','.join(['40']*16)]));metadata.append(dict(case='last-only-start'))
read=ref[10:25]+next(b for b in 'ACGT' if b!=ref[25]);rows.append('\t'.join(['last-extension',ref,read,','.join(['40']*16)]));metadata.append(dict(case='last-extension'))
read=seq[:28]+'NNNNN'+seq[33:];rows.append('\t'.join(['internal-N',ref,read,','.join(['40']*64)]));metadata.append(dict(case='internal-N'))
raw=java('org.broadinstitute.hellbender.tools.walkers.haplotypecaller.readthreading.LowQualityStagesProbe','\n'.join(rows)+'\n');assert raw[0]=='DEFAULT_MIN_BQ\t10';assert len(raw)==len(metadata)+1
for item,line in zip(metadata,raw[1:]):item['original_observation']=line.split('\t')
activity=[]
for q in [9,10,11,17,18,19]:
 for threshold in [10,18]:
  payload=f'A\tC\t{q}\t2\t{threshold}\n';a=java('org.broadinstitute.hellbender.tools.walkers.haplotypecaller.ActivityEvidenceProbe',payload)[0].split('\t');b=run([R/'target/release/examples/activity_evidence'],payload).strip().split('\t');assert a[:2]==b[:2]
  activity.append(dict(q=q,threshold=threshold,original=a,rust=b,max_likelihood_difference=max(abs(float(x)-float(y)) for x,y in zip(a[2].split(','),b[2].split(',')))))
quality=[]
for q in [9,10,11,17,18,19]:
 qs=[40]*8+[q]*5+[40]*7;payload='\t'.join(['ACGT'*5,'ACGT'*5,','.join(map(str,qs)),','.join(['45']*20),','.join(['45']*20),'60','18','true','10'])+'\n'
 a=java('org.broadinstitute.hellbender.utils.pairhmm.CallerQualityProbe',payload)[0].split('\t');b=run([R/'target/release/examples/caller_quality'],payload).strip().split('\t');assert a[:4]==b[:4]
 quality.append(dict(q=q,original=a,rust=b,capped_arrays_exact=True,likelihood_difference=abs(float(a[4])-float(b[4]))))
result=dict(stage=116,original_version='4.7.0.0',default_min_bq=10,tail_and_assembly=metadata,activity=activity,pairhmm=quality,production_admission_unchanged=True)
(R/'docs/low-quality-stages.json').write_text(json.dumps(result,indent=2)+'\n');print('Stage observations saved')
