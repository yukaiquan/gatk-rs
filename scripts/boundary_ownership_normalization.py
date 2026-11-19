#!/usr/bin/env python3
"""Diagnose repeat-induced ownership shift; never supplies inputs to native BAM audit."""
from pathlib import Path
import subprocess,json,hashlib
R=Path(__file__).resolve().parents[1];W=R/'tests/work/boundary-normalization';W.mkdir(exist_ok=True)
J=R/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar'
assert hashlib.sha256(J.read_bytes()).hexdigest()==json.loads((R/'docs/upstream-lock.json').read_text())['local_jar_sha256']
def run(cmd,data=None):
 p=subprocess.run(list(map(str,cmd)),cwd=R,input=data,text=True,capture_output=True,check=True,timeout=240);return p.stdout
run([R/'scripts/cargo-local','build','--release','--locked','--example','haplotype_events'])
run(['java','-XX:-UsePerfData','-m','jdk.compiler/com.sun.tools.javac.Main','-proc:none','-cp',J,'-d',W,R/'tests/oracles/CandidateEventsProbe.java'])
g=''.join((R/'tests/work/boundary-ownership/repeat_shift/ref.fa').read_text().splitlines()[1:])
# The recorded synthetic fixture, not a site/allele hint to the BAM audit.
ref=g[365:536];alt=ref[:84]+'A'+ref[84:];payload=f'chr1\t366\t{ref}\t{alt}\n'
a=run([R/'target/release/examples/haplotype_events','--mixed-events'],payload).strip()
b=run(['java','-XX:-UsePerfData','-cp',f'{W}:{J}','org.broadinstitute.hellbender.utils.haplotype.CandidateEventsProbe'],payload).strip();assert a==b
x=json.loads((R/'docs/boundary-ownership-results.json').read_text())
core=next(c['original_active_cores'][0] for c in x['negative_checks'] if c['case']=='repeat_shift' and c.get('original_mode')=='controlled')
normalized=int(a.split(',')[1]);assert core[0]<=449<=core[1] and not core[0]<=normalized<=core[1]
(R/'docs/boundary-ownership-normalization.json').write_text(json.dumps({'stage':98,'raw_CIGAR_insertion_anchor':449,'native_event':a,'original_component_event':b,'same_BAM_full_original_active_core':core,'normalized_start_outside_core':True,'scope':'component normalization on the same synthetic read/reference span; full original negative-case output is recorded separately'},indent=2)+'\n')
print(a,'outside',core)

run(['java','-XX:-UsePerfData','-m','jdk.compiler/com.sun.tools.javac.Main','-proc:none','-cp',J,'-d',W,R/'tests/oracles/BoundaryEventWindowProbe.java'])
e=a.split(',');event=','.join([e[1],e[3],e[4]])
regions=[('observed_core',core,[max(1,core[0]-100),min(len(g),core[1]+100)]),('counterfactual_other_core',[350,406],[250,506])]
probes=[]
for label,c,p in regions:
 payload='\t'.join(map(str,[g,*c,*p,event]))+'\n'
 response=run(['java','-XX:-UsePerfData','-cp',f'{W}:{J}','BoundaryEventWindowProbe'],payload).strip()
 probes.append({'case':label,'core':c,'padded':p,'normalized_event':event,'original_trimmer':response,'scope':'component classification, not an observed end-to-end owner transfer'})
assert probes[0]['original_trimmer']=='NO_VARIATION' and probes[1]['original_trimmer']!='NO_VARIATION'
p=R/'docs/boundary-ownership-normalization.json';v=json.loads(p.read_text());v['trimmer_probes']=probes;v['automatic_transfer_supported']=False;p.write_text(json.dumps(v,indent=2)+'\n')
