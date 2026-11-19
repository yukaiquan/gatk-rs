#!/usr/bin/env python3
"""Diagnose repeat-induced ownership shift; never supplies inputs to native BAM audit."""
from pathlib import Path
import subprocess,json,hashlib
R=Path(__file__).resolve().parents[1];W=R/'tests/work/ownership-normalization';W.mkdir(exist_ok=True)
J=R/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar'
assert hashlib.sha256(J.read_bytes()).hexdigest()==json.loads((R/'docs/upstream-lock.json').read_text())['local_jar_sha256']
def run(cmd,data=None):
 p=subprocess.run(list(map(str,cmd)),cwd=R,input=data,text=True,capture_output=True,check=True,timeout=240);return p.stdout
run([R/'scripts/cargo-local','build','--release','--locked','--example','haplotype_events'])
run(['java','-XX:-UsePerfData','-m','jdk.compiler/com.sun.tools.javac.Main','-proc:none','-cp',J,'-d',W,R/'tests/oracles/CandidateEventsProbe.java'])
g=''.join((R/'tests/work/overlap-ownership/repeat_shift/ref.fa').read_text().splitlines()[1:])
# The recorded synthetic fixture, not a site/allele hint to the BAM audit.
ref=g[365:536];alt=ref[:84]+'A'+ref[84:];payload=f'chr1\t366\t{ref}\t{alt}\n'
a=run([R/'target/release/examples/haplotype_events','--mixed-events'],payload).strip()
b=run(['java','-XX:-UsePerfData','-cp',f'{W}:{J}','org.broadinstitute.hellbender.utils.haplotype.CandidateEventsProbe'],payload).strip();assert a==b
x=json.loads((R/'docs/overlap-ownership-results.json').read_text())
core=next(c['original_active_cores'][0] for c in x['negative_checks'] if c['case']=='repeat_shift' and c.get('original_mode')=='controlled')
normalized=int(a.split(',')[1]);assert core[0]<=449<=core[1] and not core[0]<=normalized<=core[1]
(R/'docs/overlap-ownership-normalization.json').write_text(json.dumps({'stage':96,'raw_CIGAR_insertion_anchor':449,'native_event':a,'original_component_event':b,'same_BAM_full_original_active_core':core,'normalized_start_outside_core':True,'scope':'component normalization on the same synthetic read/reference span; full original negative-case output is recorded separately'},indent=2)+'\n')
print(a,'outside',core)
