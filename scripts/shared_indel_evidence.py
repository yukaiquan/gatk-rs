#!/usr/bin/env python3
"""Validate shared indel retention/removal before assembly and joint/separate equality."""
import pathlib,json,collections,subprocess,hashlib
R=pathlib.Path(__file__).resolve().parents[1];W=R/'tests/work/shared-indel'
x=json.loads((R/'docs/shared-indel-results.json').read_text())
def trace(p,label):
 f=W/p['case']/p['index']/f"native-{p['configuration']}-{label}-{p['index']}.tsv"
 return [v.split('\t') for v in f.read_text().splitlines()]
def regional(rows):
 regions=[v for v in rows if v[0]=='REGION'];out={}
 for row in rows:
  if row[0] not in ['ATTACH','READ','HAP','WINDOW']:continue
  core=tuple(map(int,regions[int(row[1])][1:3]));out.setdefault(core,collections.Counter()).update([tuple([row[0]]+row[2:])])
 return out
checks=[]
for p in x['profiles']:
 if p['interval_mode']!='joint':continue
 site=p['shared_site'];rows=trace(p,'joint');joint,left,right=regional(rows),regional(trace(p,'left')),regional(trace(p,'right'))
 assert len(joint)==2 and len(left)==len(right)==1 and not left.keys()&right.keys() and joint=={**left,**right}
 separate=[q for q in x['profiles'] if all(q[k]==p[k] for k in ['case','index','configuration']) and q['interval_mode'] in ['left','right']]
 union={tuple(r['site']):r['fields'] for q in separate for r in q['records']}
 assert {tuple(r['site']):r['fields'] for r in p['records']}==union
 fasta=(W/p['case']/p['index']/'ref.fa').read_text();ref=''.join(v for v in fasta.splitlines() if not v.startswith('>'))
 changes=[]
 for label in ['joint','left','right']:
  records=trace(p,label);regions=[r for r in records if r[0]=='REGION']
  for a in [r for r in records if r[0]=='ATTACH' and r[2]=='shared1']:
   core=tuple(map(int,regions[int(a[1])][1:3]));start=int(a[3]);seq=a[5];owner=core[0]<=site<=core[1]
   if owner:assert ('I' if 'insert' in p['case'] else 'D') in a[4]
   else:assert 'I' not in a[4] and 'D' not in a[4] and (start>site+1 or start+len(seq)-1<site) and seq==ref[start-1:start-1+len(seq)]
   scored=[r for r in records if r[0]=='READ' and r[1]==a[1] and r[2]=='shared1'];assert len(scored)==1
   s=scored[0];begin=int(s[3]);bases=s[5]
   if owner:assert ('I' if 'insert' in p['case'] else 'D') in s[4]
   else:assert 'I' not in s[4] and 'D' not in s[4] and (begin>site+1 or begin+len(bases)-1<site) and bases==ref[begin-1:begin-1+len(bases)]
   changes.append(dict(request=label,core=core,attached_start=start,prepared_start=begin,indel_retained=owner,foreign_indel_clipped_before_assembly=not owner))
 for r in p['records']:assert r['fields']['AD']==('11,11' if int(r['site'][1])==site else '12,10')
 checks.append(dict(case=p['case'],index=p['index'],configuration=p['configuration'],joint_separate_regional_evidence_exact=True,joint_separate_target_fields_exact=True,shared_read_clipping=changes))
assert len(checks)==16
for p in x['profiles']:
 assert p['target_fields_exact'] and p['scan_index_trace_exact']
 assert all(all(d[k] for k in ['candidates_exact','prepared_reads_exact','component_attachment_exact','original_attached_names_exact']) for d in p['details'])
result=dict(stage=105,checks=checks,interpretation='A shared indel is present in owner-region attachment and scoring evidence; original-method clipping removes it before other-region assembly. Stock full-command candidates and prepared read/quality multisets match; no final no-call inference is used.')
(R/'docs/shared-indel-evidence.json').write_text(json.dumps(result,indent=2)+'\n');print('16 joint/separate evidence comparisons and explicit shared-indel clipping verified')
