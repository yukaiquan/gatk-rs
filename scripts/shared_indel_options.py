#!/usr/bin/env python3
"""The new admission path requires explicit, correctly nested test-only options."""
import pathlib,json,subprocess,os,shutil
R=pathlib.Path(__file__).resolve().parents[1];W=R/'tests/work/shared-indel-options';W.mkdir(exist_ok=True)
b=subprocess.check_output([R/'scripts/cargo-local','test','--release','--locked','--test','bam_ownership_audit','--no-run','--message-format=json'],cwd=R,text=True)
binary=next(x['executable'] for x in map(json.loads,b.splitlines()) if x.get('executable') and x['target']['name']=='bam_ownership_audit')
checks=[]
for access in ['scan','bai','csi']:
 source=R/'tests/work/shared-indel/left_insert'/('bai' if access=='scan' else access);folder=W/access;folder.mkdir(exist_ok=True)
 for name in ['reads.bam','ref.fa','ref.fa.fai','ref.dict']+([] if access=='scan' else ['reads.bam.'+access]):shutil.copyfile(source/name,folder/name)
 for model in ['CONSERVATIVE','NONE']:
  for setting in ['absent','missing_parent','missing_clip','conflicting_snp']:
   out=folder/f'{model}-{setting}.vcf';trace=out.with_suffix('.tsv');out.unlink(missing_ok=True);trace.unlink(missing_ok=True)
   env=dict(os.environ,PATH='',GATK_RS_OWNERSHIP_QUIET_INTERVAL='1',GATK_RS_OWNERSHIP_PADDED_READS='1',GATK_RS_OWNERSHIP_DISCONNECTED='1',GATK_RS_OWNERSHIP_SHARED_DOMAINS='1',GATK_RS_OWNERSHIP_SHARED_INDEL='1',GATK_RS_OWNERSHIP_DISJOINT_CLIP='1',GATK_RS_OWNERSHIP_BAM=str(folder/'reads.bam'),GATK_RS_OWNERSHIP_FASTA=str(folder/'ref.fa'),GATK_RS_OWNERSHIP_MODEL=model,GATK_RS_OWNERSHIP_OUTPUT=str(out),GATK_RS_OWNERSHIP_TRACE=str(trace),GATK_RS_OWNERSHIP_INTERVALS='chr1:350-505;chr1:600-751')
   env.pop('GATK_RS_OWNERSHIP_INDEXED',None)
   if access!='scan':env['GATK_RS_OWNERSHIP_INDEXED']='1'
   if setting=='conflicting_snp':env['GATK_RS_OWNERSHIP_SHARED_SNP']='1'
   else:env.pop({'absent':'GATK_RS_OWNERSHIP_SHARED_INDEL','missing_parent':'GATK_RS_OWNERSHIP_SHARED_DOMAINS','missing_clip':'GATK_RS_OWNERSHIP_DISJOINT_CLIP'}[setting])
   p=subprocess.run([binary,'--ignored','--exact','audit','--nocapture'],env=env,cwd=R,capture_output=True,text=True,timeout=120)
   reason=p.stderr.split('Err` value: ')[-1].split('\n')[0];expected='nonreference shared evidence' if setting=='absent' else 'shared indel audit requires shared domains'
   assert p.returncode and expected in reason and not out.exists() and not trace.exists(),reason
   checks.append(dict(access=access,model=model,setting=setting,reason=reason,no_output_or_trace=True))
(R/'docs/shared-indel-options.json').write_text(json.dumps(dict(stage=105,checks=checks),indent=2)+'\n');print('24 option gating checks passed')
