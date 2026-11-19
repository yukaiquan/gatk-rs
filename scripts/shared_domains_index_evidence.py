#!/usr/bin/env python3
"""Distinguish repeated physical chunks from separate physical BAM records."""
import pathlib,json,hashlib,collections,subprocess
from shared_domains_index import data_chunks
R=pathlib.Path(__file__).resolve().parents[1];W=R/'tests/work/shared-domains'
x=json.loads((R/'docs/shared-domains-results.json').read_text());b=json.loads((R/'docs/shared-domains-boundaries.json').read_text())
shared=next(v['shared_records'] for v in x['physical_inventories'] if v['case']=='insert_two')
assert len(shared)==2 and shared[0]['start']!=shared[1]['start']
checks=[]
for kind in ['bai','csi']:
 normal=W/'insert_two'/(kind+'-normal');repeated=W/'insert_two'/(kind+'-repeated_chunks');missing=W/(kind+'-omit_shared')
 assert (normal/'reads.bam').read_bytes()==(repeated/'reads.bam').read_bytes()==(missing/'reads.bam').read_bytes()
 def chunks(folder):return data_chunks(pathlib.Path(str(folder/'reads.bam')+'.'+kind))
 a,z,m=chunks(normal),chunks(repeated),chunks(missing)
 assert collections.Counter(z)==collections.Counter({v:2*n for v,n in collections.Counter(a).items()})
 per_record=[]
 for record in shared:
  def coverage(ch):return sum(left<=record['start'] and record['end']<=right for left,right in ch)
  assert record['start']>>16<record['end']>>16
  assert coverage(a)>=1 and coverage(z)==2*coverage(a)
  assert coverage(m)==(coverage(a) if record['name']=='shared0' else 0)
  per_record.append(dict(name=record['name'],physical_start=record['start'],physical_end=record['end'],normal_chunk_coverage=coverage(a),repeated_chunk_coverage=coverage(z),omitted_index_chunk_coverage=coverage(m)))
 checks.append(dict(index=kind,same_bam_bytes=True,raw_chunks_before=len(a),raw_chunks_repeated=len(z),records=per_record,index_hashes={label:hashlib.sha256(pathlib.Path(str(folder/'reads.bam')+'.'+kind).read_bytes()).hexdigest() for label,folder in [('normal',normal),('repeated',repeated),('omitted',missing)]}))
py=R/'upstream/csi-oracle-venv/bin/python'
code="""import pysam,sys,json
f=pysam.AlignmentFile(sys.argv[1],'rb');rows=[]
while True:
 a=f.tell()
 try:r=next(f)
 except StopIteration:break
 if r.query_name=='shared0':rows.append(dict(start=a,end=f.tell(),sam=r.to_string()))
print(json.dumps(rows))
"""
p=subprocess.run([str(py),'-c',code,str(W/'duplicate_name/reads.bam')],capture_output=True,text=True,check=True)
identical=json.loads(p.stdout);assert len(identical)==2 and identical[0]['start']!=identical[1]['start'] and identical[0]['sam']==identical[1]['sam']
rejections=[n for n in b['negative_checks'] if n['case']=='duplicate_name'];assert len(rejections)==6 and all('duplicate read name' in n['reason'] and n['no_output_or_trace'] for n in rejections)
result=dict(stage=103,checks=checks,identical_records=dict(distinct_physical_offsets=[r['start'] for r in identical],identical_sam_fields=True,caller_explicitly_rejects_duplicate_names=True,not_silently_collapsed=True),scope='native index merges physical chunk ranges; caller preserves distinct named records and explicitly rejects duplicate read identity')
def regional_evidence(path):
 rows=[v.split('\t') for v in path.read_text().splitlines()];regions=[v for v in rows if v[0]=='REGION'];out={}
 for row in rows:
  if row[0] not in ['ATTACH','READ','HAP','WINDOW']:continue
  core=tuple(map(int,regions[int(row[1])][1:3]));out.setdefault(core,collections.Counter()).update([tuple([row[0]]+row[2:])])
 return out
relations=[]
for relation in x['relationships']:
 case,kind,mode=relation['case'],relation['index'],relation['configuration'];folder=W/case/(kind+'-normal')
 def evidence(label):return regional_evidence(folder/f'native-{mode}-{label}-{kind}.tsv')
 joint,left,right=evidence('joint'),evidence('left'),evidence('right')
 assert len(joint)==2 and len(left)==len(right)==1 and not left.keys()&right.keys()
 assert joint=={**left,**right}
 if case=='insert_two':
  assert joint==evidence('duplicate_union')
  assert joint==regional_evidence(W/case/(kind+'-repeated_chunks')/f'native-{mode}-joint-{kind}.tsv')
 relations.append(dict(case=case,index=kind,configuration=mode,joint_separate_attachment_and_candidate_evidence_exact=True,cores=[list(c) for c in joint]))
result['joint_separate_evidence']=relations
(R/'docs/shared-domains-index-evidence.json').write_text(json.dumps(result,indent=2)+'\n');print('physical chunk repetition, real record multiplicity and omitted shared record verified')
