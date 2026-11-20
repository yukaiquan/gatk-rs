#!/usr/bin/env python3
"""Historical milestone-105 witness (b485a32); use output_publication_audit.py on current HEAD."""
import pathlib,subprocess,json,os,hashlib
R=pathlib.Path(__file__).resolve().parents[1];W=R/'tests/work/caller-entry-gates';W.mkdir(exist_ok=True)
b=subprocess.check_output([R/'scripts/cargo-local','test','--release','--locked','--test','bam_ownership_audit','--no-run','--message-format=json'],cwd=R,text=True)
binary=next(x['executable'] for x in map(json.loads,b.splitlines()) if x.get('executable') and x['target']['name']=='bam_ownership_audit')
f=R/'tests/work/shared-indel/left_insert/bai'
base=dict(os.environ,PATH='',GATK_RS_OWNERSHIP_QUIET_INTERVAL='1',GATK_RS_OWNERSHIP_PADDED_READS='1',GATK_RS_OWNERSHIP_DISCONNECTED='1',GATK_RS_OWNERSHIP_SHARED_DOMAINS='1',GATK_RS_OWNERSHIP_SHARED_INDEL='1',GATK_RS_OWNERSHIP_DISJOINT_CLIP='1',GATK_RS_OWNERSHIP_BAM=str(f/'reads.bam'),GATK_RS_OWNERSHIP_FASTA=str(f/'ref.fa'),GATK_RS_OWNERSHIP_MODEL='CONSERVATIVE',GATK_RS_OWNERSHIP_INTERVALS='chr1:350-505;chr1:600-751')
base.pop('GATK_RS_OWNERSHIP_SHARED_SNP',None);base.pop('GATK_RS_OWNERSHIP_INDEXED',None)
output=W/'vcf-destination-directory';output.mkdir(exist_ok=True);trace=W/'owned-partial-trace.tsv';trace.unlink(missing_ok=True)
env=dict(base,GATK_RS_OWNERSHIP_OUTPUT=str(output),GATK_RS_OWNERSHIP_TRACE=str(trace))
p=subprocess.run([binary,'--ignored','--exact','audit','--nocapture'],cwd=R,env=env,capture_output=True,text=True,timeout=120)
try:
 assert p.returncode and output.is_dir() and trace.is_file() and trace.stat().st_size>0
 failure=dict(exit=p.returncode,vcf_destination_is_directory=True,partial_trace_left=True,trace_sha256=hashlib.sha256(trace.read_bytes()).hexdigest(),interpretation='test adapter writes trace before VCF; a VCF I/O failure leaves a trace. Gate 5 is blocked; input-validation no-artifact checks do not prove transactional output.')
finally:trace.unlink(missing_ok=True)
output.rmdir()
code=(R/'tests/bam_ownership_audit.rs').read_text();main=(R/'src/main.rs').read_text();lib=(R/'src/lib.rs').read_text()
assert '#[ignore =' in code and 'std::env::var("GATK_RS_OWNERSHIP_BAM")' in code and 'support/event_ownership.rs' in code
assert '"HaplotypeCaller" =>' not in main and 'args[0] == "HaplotypeCaller"' not in main
result=dict(stage=105,promotion_decision='blocked',gate1='independent numerical components exist, but combined orchestration and ownership/window support remain in ignored tests',gate5_observation=failure,probe_artifacts_cleaned=True,public_command_enabled=False,scope='I/O failure witness is a release blocker, not a passing failure-atomicity claim',sha256={p:hashlib.sha256((R/p).read_bytes()).hexdigest() for p in ['src/main.rs','src/lib.rs','tests/bam_ownership_audit.rs','docs/CALLER-RELEASE-GATES.md']})
(R/'docs/caller-entry-gate-audit.json').write_text(json.dumps(result,indent=2)+'\n');print('entry remains blocked; reproduced partial trace on output I/O failure, cleaned owned probe artifacts')
