#!/usr/bin/env python3
"""Save reviewable exact call values and candidate-projection counts from completed audits."""
import pathlib,json,hashlib
R=pathlib.Path(__file__).resolve().parents[1];W=R/'tests/work/boundary-ownership'
x=json.loads((R/'docs/boundary-ownership-results.json').read_text());assert x['strict_gate_passed']
def decode(p):
 result=[]
 for line in p.read_text().splitlines():
  if line.startswith('#'):continue
  f=line.split('\t');v=dict(zip(f[8].split(':'),f[9].split(':')))
  result.append({'CHROM':f[0],'POS':int(f[1]),'REF':f[3],'ALT':f[4],**{k:v[k] for k in ['GT','PL','GQ','AD']}})
 assert len({(v['CHROM'],v['POS']) for v in result})==len(result)
 return sorted(result,key=lambda v:(v['CHROM'],v['POS']))
profiles=[]
for p in x['profiles']:
 folder=W/p['case']
 assert all(hashlib.sha256((folder/name).read_bytes()).hexdigest()==value for name,value in p['input_hashes'].items())
 for mode,model in [('default','CONSERVATIVE'),('controlled','NONE')]:
  native=decode(folder/f'native-{model}.vcf');original=decode(folder/f'original-{mode}.vcf');assert native==original
  rows=[s.split('\t') for s in (folder/f'native-{model}.tsv').read_text().splitlines()]
  merges=[{'region_index':int(s[1]),'broad_candidates':int(s[2]),'unique_projected_candidates':int(s[3])} for s in rows if s[0]=='MERGE']
  assert len(merges)==2 and all(m['broad_candidates']==2 and m['unique_projected_candidates']==2 for m in merges)
  profiles.append({'case':p['case'],'mode':mode,'exact_native_and_original_records':native,'candidate_projection':merges,'no_duplicate_positions':True})
(R/'docs/boundary-ownership-call-matrix.json').write_text(json.dumps({'stage':98,'profiles':profiles,'all_records_exact':True},indent=2)+'\n');print(len(profiles), 'call profiles with no candidate merges exact')
