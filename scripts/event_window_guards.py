#!/usr/bin/env python3
"""Corrupt late BGZF input must never leave a candidate artifact."""
import json,pathlib,subprocess,os
R=pathlib.Path(__file__).resolve().parents[1];W=R/'tests/work/event-window-audit';G=W/'corruption';G.mkdir(exist_ok=True)
p=subprocess.run([str(R/'scripts/cargo-local'),'test','--release','--locked','--test','bam_mixed_candidate_audit','--no-run','--message-format=json'],cwd=R,text=True,capture_output=True);assert p.returncode==0,p.stderr
binary=next(x['executable'] for x in map(json.loads,p.stdout.splitlines()) if x.get('executable') and x['target']['name']=='bam_mixed_candidate_audit')
raw=bytearray((W/'ins_trans/reads.bam').read_bytes());positions=[];offset=0
while offset<len(raw):
 size=int.from_bytes(raw[offset+16:offset+18],'little')+1;positions.append((offset,size));offset+=size
assert offset==len(raw) and len(positions)>4
start,size=positions[-2];bad=raw.copy();bad[start+size-8]^=1
results=[]
for name,data in [('late_crc',bad),('late_truncation',raw[:start+size-4])]:
 bam=G/(name+'.bam');bam.write_bytes(data);out=G/(name+'.vcf');out.unlink(missing_ok=True)
 env=dict(os.environ,PATH='',GATK_RS_AUDIT_EVENT_TRIM='1',GATK_RS_AUDIT_BAM=str(bam),GATK_RS_AUDIT_FASTA=str(W/'ins_trans/ref.fa'),GATK_RS_AUDIT_MODEL='CONSERVATIVE',GATK_RS_AUDIT_OUTPUT=str(out),GATK_RS_AUDIT_PADDING='100')
 p=subprocess.run([binary,'--ignored','--exact','audit','--nocapture'],cwd=R,env=env,text=True,capture_output=True);assert p.returncode!=0 and not out.exists()
 results.append({'case':name,'exit':p.returncode,'error':p.stderr[-2000:],'artifact_absent':True,'PATH_empty':True})
assert not (R/'examples/bam_mixed_candidates.rs').exists()
(R/'docs/event-window-guard-results.json').write_text(json.dumps({'stage':93,'public_example_absent':True,'cases':results},indent=2)+'\n');print('2 late-corruption guards pass; public example absent')
