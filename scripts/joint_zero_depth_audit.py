#!/usr/bin/env python3
"""Saved synthetic gVCFs only: independent joint DP0 admission and evidence diagnostics.

Never generates BAMs, never calls HaplotypeCaller/CombineGVCFs, and never runs
pending BAM integrations. Diagnostic edits are copies, not native producer claims.
"""
import argparse, hashlib, json, subprocess
from pathlib import Path
R=Path(__file__).resolve().parents[1]
p=argparse.ArgumentParser(description=__doc__)
p.add_argument('--saved',required=True,type=Path);p.add_argument('--fixture',required=True,type=Path);p.add_argument('--out',required=True,type=Path)
a=p.parse_args();S=a.saved.resolve();F=a.fixture.resolve();O=a.out.resolve();O.mkdir(parents=True,exist_ok=False)
J=R/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar';EX=R/'target/debug/examples/native_joint_profiles_dev'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
pin=json.loads((R/'docs/upstream-lock.json').read_text())['local_jar_sha256'];assert sha(J)==pin
old=json.loads((R/'docs/core-gvcf-acceptance.json').read_text());evidence={c['case']:c for c in old['cases']}
report={'jar_sha256':pin,'scope':'Existing original synthetic gVCF inputs, no BAM/HC/Combine execution. Diagnostic copies separate from native admission.','comparisons':[],'diagnostics':[],'guards':[]}
def rows(p):return [l for l in p.read_text().splitlines() if not l.startswith('#')]
def run(cmd,rust=True):return subprocess.run(list(map(str,cmd)),capture_output=True,text=True,env={'PATH':''} if rust else None,timeout=180)
def original(source,dest):
 q=run(['java','-XX:-UsePerfData','-Xmx512m','-jar',J,'GenotypeGVCFs','-R',F/'ref.fa','-V',source,'-O',dest],False)
 (O/(dest.stem+'.stderr')).write_text(q.stderr);assert q.returncode==0,q.stderr[-3000:]
def snapshot():return {str(p):sha(p) for p in O.rglob('*') if p.is_file()}
def refuse(label,cmd):
 before=snapshot();q=run(cmd);assert q.returncode==2 and before==snapshot(),(label,q.stderr);report['guards'].append({'case':label,'error':q.stderr.strip()})
for name,c in evidence.items():
 d=S/name;inputs=[F/'A.g.vcf',F/'B.g.vcf' if name=='covered_reference' else d/'B.g.vcf']
 for path in inputs:assert sha(path)==c['untouched_original_input_hashes'][str(path)]
 before={str(x):sha(x) for x in inputs}
 for order in [(0,1),(1,0)]:
  label=name+''.join(map(str,order));source=d/('order'+''.join(map(str,order)))/'original.g.vcf'
  expected=O/(label+'.original.vcf');original(source,expected)
  assert rows(expected)==c['orders'][0]['original_final_rows']
  dest=O/(label+'.rust.vcf');cmd=[EX,'snp',F/'ref.fa',*[inputs[i] for i in order],dest];q=run(cmd);assert q.returncode==0,q.stderr
  assert rows(dest)==rows(expected),(name,order,rows(dest),rows(expected))
  report['comparisons'].append({'case':name,'order':order,'input_sha256':before,'complete_final_rows':rows(dest),'rust_sha256':sha(dest),'original_sha256':sha(expected),'headers_identical':dest.read_bytes()==expected.read_bytes()})
  refuse(label+'-existing',cmd)
  side=O/(label+'.sidecar.vcf');Path(str(side)+'.idx').write_text('preserve\n');refuse(label+'-sidecar',cmd[:-1]+[side])
 assert before=={str(x):sha(x) for x in inputs}
base=S/'zero_depth_reference/order01/original.g.vcf';source_lines=base.read_text().splitlines();i=next(i for i,l in enumerate(source_lines) if not l.startswith('#') and l.split('\t')[4]!='<NON_REF>');f=source_lines[i].split('\t')
cases={'explicit_zero':f[10],'missing':'./.','zero_called_gt':f[10].replace('./.','0/0',1),'positive_flat':'./.:.:12:0:12:0,0,0,0,0,0','positive_low':'./.:.:12:1:12:0,1,40,1,40,40','positive_reference':'./.:.:24:72:24:0,72,1074,72,1074,1074','zero_missing_pl':'./.:.:0:0:0:.','zero_nonflat':'./.:.:0:0:0:0,1,40,1,40,40'}
for name,value in cases.items():
 g=f.copy();g[10]=value;ls=source_lines.copy();ls[i]='\t'.join(g);source=O/(name+'.diagnostic.g.vcf');source.write_text('\n'.join(ls)+'\n');dest=O/(name+'.diagnostic.vcf');original(source,dest)
 final=rows(dest);assert len(final)==1
 result={'case':name,'input_B':value,'complete_original_row':final[0],'diagnostic_only':True}
 fields=dict(zip(f[8].split(':'),value.split(':')))
 args=[fields.get(k,'.') for k in ['DP','GQ','MIN_DP','PL','AD']]
 q=run([R/'target/debug/examples/joint_genotype_projection_dev',*args])
 if name in ['zero_missing_pl','zero_nonflat']:
  assert q.returncode==2;result['projection_refusal']=q.stderr.strip()
 else:
  assert q.returncode==0,q.stderr
  target=final[0].split('\t');sample=dict(zip(target[8].split(':'),target[10].split(':')))
  assert q.stdout.strip().split('\t')==[sample.get(k,'.') for k in ['GT','DP','GQ','PL','AD']]
  result['projection_matches_original_B']=True
  state='missing' if name=='missing' else fields['DP']+':'+fields['PL']
  qual=run([R/'target/debug/examples/site_qual_dev','24:465,0,465,501,501,1002',state]);assert qual.returncode==0,qual.stderr
  assert f'{float(qual.stdout.split()[0]):.2f}'==target[5]
  result['posterior_qual_matches_original']=True
 report['diagnostics'].append(result)
# Bad original-producer copies; no source rewrite, no field borrowing.
zero=(S/'zero_depth_reference/B.g.vcf').read_text();line=next(l for l in zero.splitlines() if not l.startswith('#'));f=line.split('\t')
mutations={}
for key,value in {'missing':'./.','uncalled_producer':'./.:0:0:0:0,0,0','nonflat_zero':'0/0:0:0:0:0,1,40','inconsistent_gq':'0/0:0:1:0:0,0,0','positive_flat_long':'0/0:12:0:12:0,0,0'}.items():
 fields=f.copy();fields[9]=value;mutations[key]=zero.replace(line,'\t'.join(fields))
mutations['late_bad_row']=zero+'chr1\t561\tbroken\n'
for name,text in mutations.items():
 bad=O/(name+'.bad.g.vcf');bad.write_text(text)
 for order in [(F/'A.g.vcf',bad),(bad,F/'A.g.vcf')]:
  for exists in [False,True]:
   dest=O/(name+str(len(report['guards']))+'.vcf')
   if exists:dest.write_text('preserve\n')
   refuse(name,[EX,'snp',F/'ref.fa',*order,dest])
report['note']='Native file admission expands only canonical explicit DP0; missing, positive-flat and malformed producer states remain refused. Diagnostic INFO/DP is intentionally unchanged, not a native-consistency claim. Headers/provenance differ; entire data rows compared.'
(O/'results.json').write_text(json.dumps(report,indent=2)+'\n')
print('PASS',len(report['comparisons']),'complete native comparisons,',len(report['diagnostics']),'state diagnostics,',len(report['guards']),'guards')
