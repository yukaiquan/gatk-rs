#!/usr/bin/env python3
"""Local candidate/read evidence ablation: PCR preparation and Q45 flooring independently."""
import json,pathlib,subprocess
R=pathlib.Path(__file__).resolve().parents[1];trace=json.loads((R/'docs/mixed-pl-trace-results.json').read_text())
def run(name,data,args=()):
 p=subprocess.run([str(R/'target/release/examples'/name),*args],input=data,text=True,capture_output=True,cwd=R,timeout=240);assert p.returncode==0,p.stderr;return p.stdout.strip()
def mt(m):return ';'.join(','.join(map(str,r)) for r in m)
summary=[]
for p in trace['profiles']:
 ref=p['local_reference'];reads=p['local_prepared_reads'];corrected=[];quality_changes=0
 for r in reads:
  f=r.split('\t');a=run('pcr_error','\t'.join(['CONSERVATIVE',f[0],f[2],f[3]])+'\n').split('\t');updated='\t'.join([f[0],f[1],a[1],a[2],f[4]]);corrected.append(updated)
  quality_changes+=sum(x!=y for old,new in zip(f[2:4],a[1:]) for x,y in zip(old.split(','),new.split(',')))
 cases=[]
 for model,prepared in [('NONE',reads),('CONSERVATIVE',corrected)]:
  head='\t'.join(['15',ref,','.join(x.split('\t')[0] for x in reads),'0']);lines=run('candidate_likelihoods',head+'\n'+'\n'.join(prepared)+'\n').splitlines();haps=[x.split('\t')[0] for x in lines[1:]];raw=[list(map(float,x.split('\t')[2].split(','))) for x in lines[1:]]
  assert set(haps)==set(p['local_haplotypes'])
  payload='\t'.join([str(haps.index(ref)),'-4.5','true','.02',','.join(str(len(x.split('\t')[0])) for x in prepared),mt(raw)])+'\n';post=run('likelihood_postprocess',payload).split('\t');assert post[1]=='.'
  for stage,m in [('raw',mt(raw)),('Q45',post[3])]:
   data='\t'.join(['chr1','231','15',ref,','.join(haps),m])+'\n';text=run('multi_site_genotype',data,['--mixed-events','--annotations']);records={}
   for row in text.split('|'):
    f=row.split('\t');e=f[0].split(',');records[':'.join([e[0],e[1],e[3],e[4]])]={'FORMAT/GT':f[5],'FORMAT/PL':f[4],'FORMAT/GQ':str(min(99,int(f[6]))),'FORMAT/AD':f[7]}
   compared=[]
   for c in p['commands']:
    if (model=='NONE') != (c['mode']=='controlled'):continue
    assert sorted(prepared)==sorted(c['trace']['read_inputs']),('quality mismatch',p['case'],model)
    comparisons={key:{field:{'component':value,'original':c['vcf_records'].get(key,{}).get(field),'equal':value==c['vcf_records'].get(key,{}).get(field)} for field,value in fields.items()} for key,fields in records.items()}
    assert set(records)==set(c['vcf_records'])
    compared.append({'mode':c['mode'],'records':comparisons})
   cases.append({'model':model,'normalization':stage,'comparisons':compared})
 folder=R/'tests/work/mixed-pl-trace'/p['case'];guards=[]
 for name,args in [('bam_multi_region',[folder/'reads.bam',folder/'ref.fa','15','--multi-snps','--caller-fixed-likelihoods']),('bam_experimental_vcf',[folder/'reads.bam',folder/'ref.fa','chr1','231','311','15','--partial-indel'])]:
  q=subprocess.run([str(R/'target/release/examples'/name),*map(str,args)],text=True,capture_output=True,cwd=R);assert q.returncode==2 and not q.stdout
  guards.append({'entry':name,'error':q.stderr.strip(),'stdout_empty':True})
 summary.append({'BAM_refusal_guards':guards,'case':p['case'],'PCR_quality_entries_changed':quality_changes,'native_PCR_preparation_matches_original_trace':True,'candidate_sets_unchanged':True,'stages':cases})
assert all(p['PCR_quality_entries_changed']>0 for p in summary)
assert all(v['equal'] for p in summary for s in p['stages'] if s['normalization']=='Q45' for c in s['comparisons'] for fields in c['records'].values() for v in fields.values())
assert any(not fields['FORMAT/PL']['equal'] for p in summary if p['case']=='ins_cis_four' for s in p['stages'] if s['model']=='NONE' and s['normalization']=='raw' for c in s['comparisons'] for fields in c['records'].values())
result={'stage':90,'profiles':summary,'scope':'local synthetic read assembly with existing native PCR and normalization modules; expected VCF used only for comparison, not output; trace establishes correct preprocessing; no mixed BAM caller'}
(R/'docs/mixed-pl-ablation-results.json').write_text(json.dumps(result,indent=2)+'\n')
for stage in ['raw','Q45']:
 total=equal=0
 for p in summary:
  for s in p['stages']:
   if s['normalization']==stage:
    for c in s['comparisons']:
     for fields in c['records'].values():total+=1;equal+=fields['FORMAT/PL']['equal']
 print(stage,equal,'/',total,'PL match')
