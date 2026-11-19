#!/usr/bin/env python3
"""Test-only independent mixed BAM candidate flow; fail compatibility gate on any admitted mismatch."""
import hashlib,json,pathlib,random,subprocess,os,sys
from bam_fixtures import header,record,bgzf
from fasta_fixtures import write_reference
R=pathlib.Path(__file__).resolve().parents[1];W=R/'tests/work/independent-mixed-audit';W.mkdir(parents=True,exist_ok=True)
J=R/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar';assert hashlib.sha256(J.read_bytes()).hexdigest()==json.loads((R/'docs/upstream-lock.json').read_text())['local_jar_sha256']
def proc(cmd,data=None,env=None):return subprocess.run(list(map(str,cmd)),cwd=R,input=data,text=True,capture_output=True,timeout=240,env=env)
def run(cmd):
 p=proc(cmd);assert p.returncode==0,p.stderr[-3000:];return p.stdout
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
b=run([R/'scripts/cargo-local','test','--release','--locked','--test','bam_mixed_candidate_audit','--no-run','--message-format=json']);binary=next(x['executable'] for x in map(json.loads,b.splitlines()) if x.get('executable') and x['target']['name']=='bam_mixed_candidate_audit')
gatk=['java','-XX:-UsePerfData','-Xmx512m','-jar',str(J)]
controlled=['--pair-hmm-implementation','EXACT','--pcr-indel-model','NONE','--kmer-size','15','--smith-waterman','JAVA','--native-pair-hmm-threads','1']
def decode(p):
 records={};metadata=[];samples=[]
 for line in p.read_text().splitlines():
  if line.startswith('##'):metadata.append(line);continue
  if line.startswith('#CHROM'):samples=line.split('\t')[9:];continue
  f=line.split('\t');assert len(f)==10,(p,line)
  key=':'.join([f[0],f[1],f[3],f[4]]);assert key not in records
  fields=dict(zip(['CHROM','POS','ID','REF','ALT','QUAL','FILTER'],f[:7]));fields['FORMAT']=f[8];fields['SAMPLE']=samples[0]
  for v in ([] if f[7]=='.' else f[7].split(';')):
   a,sep,b=v.partition('=');fields['INFO/'+a]=b if sep else True
  for a,b in zip(f[8].split(':'),f[9].split(':')):fields['FORMAT/'+a]=b
  records[key]=fields
 return records,metadata
def comparison(a,b):
 out=[];counts={}
 for key in sorted(a.keys()|b.keys(),key=lambda x:(x.split(':')[0],int(x.split(':')[1]),x)):
  x=a.get(key,{});y=b.get(key,{});diff={}
  for f in sorted(x.keys()|y.keys()):
   u=x.get(f);v=y.get(f)
   status='equal' if u==v else ('missing_rust' if v is None else 'missing_gatk' if u is None else 'unavailable_rust' if v=='.' and u!='.' else 'different')
   diff[f]={'gatk':u,'rust':v,'status':status};counts[status]=counts.get(status,0)+1
  out.append({'site':key,'presence':'both' if x and y else 'gatk_only' if x else 'rust_only','fields':diff})
 return {'field_counts':counts,'records':out}

cases=[('ins_cis','I','cis',230,False,False,10),('ins_trans','I','trans',230,False,False,10),('del_cis','D','cis',230,False,False,10),('del_trans','D','trans',230,False,False,10),('repeat_ins_cis','I','cis',230,True,False,10),('repeat_del_trans','D','trans',230,True,False,10),('left_ins_cis','I','cis',0,False,False,10),('right_del_trans','D','trans',919,False,False,10),('overlap_ins','I','cis',230,False,True,10),('overlap_del','D','cis',230,False,True,10),('repeat_ins_trans','I','trans',230,True,False,10),('repeat_del_cis','D','cis',230,True,False,10),('norm_boundary_cis','I','cis',230,True,False,10),('norm_boundary_trans','D','trans',230,True,False,10),('new_cis','I','cis',400,False,False,2),('new_trans','D','trans',400,False,False,2),('low_coverage','I','cis',400,False,False,1),('partial_span','I','cis',400,False,False,2),('spanning_snp','D','trans',400,False,False,2),('leading_gap','I','cis',0,False,False,2),('duplicate_name','I','cis',400,False,False,2),('late_N','I','cis',400,False,False,2)]
expected_reject={'norm_boundary_trans','low_coverage','partial_span','spanning_snp','leading_gap','duplicate_name','late_N'}
padding=0 if sys.argv[1:]==['--unpadded'] else 100
assert sys.argv[1:] in ([],['--unpadded'])
profiles=[];mismatches=0;unexpected_refusals=[]
for name,op,phase,origin,repeat,overlap,n in cases:
 rng=random.Random(470088);genome=''.join(rng.choice('ACGT') for _ in range(1000))
 if repeat:genome=genome[:origin+33]+'A'*10+genome[origin+43:]
 ref=genome[origin:origin+81];pos=32 if name.startswith('norm_boundary') else 39 if overlap else 20;cut=40;gaplen=1
 if name=='spanning_snp':pos=41;gaplen=3
 if name=='leading_gap':cut=0
 ins='A' if repeat else next(a for a in 'ACGT' if a not in ref[max(0,cut-1):cut+1]);sn=list(ref);sn[pos]='ACGT'[('ACGT'.index(sn[pos])+1)%4];sn=''.join(sn)
 change=lambda s:s[:cut]+(ins+s[cut:] if op=='I' else s[cut+gaplen:])
 gap=((cut,0),(gaplen,1 if op=='I' else 2),(81-cut if op=='I' else 81-cut-gaplen,0));gap=tuple(x for x in gap if x[0])
 rows=[(ref,((81,0),))]*n+[(change(sn),gap)]*n if phase=='cis' else [(sn,((81,0),))]*n+[(change(ref),gap)]*n
 folder=W/name;folder.mkdir(exist_ok=True);bam=folder/'reads.bam';fa=folder/'ref.fa';write_reference(fa,[('chr1',genome)])
 h=header('@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:1000\n@RG\tID:r\tSM:sample_A\tPL:ILLUMINA\n')
 encoded=[]
 for i,(seq,cig) in enumerate(rows):
  if name=='late_N' and i==len(rows)-1:seq='N'+seq[1:]
  encoded.append(record(name='same' if name=='duplicate_name' else f'r{i}',pos=origin+(1 if name=='partial_span' and i==len(rows)-1 else 0),seq=seq,cigar=cig,qual=bytes([40]*len(seq))))
 bam.write_bytes(bgzf(h+b''.join(encoded),31 if phase=='trans' else 60000));before=sha(bam),sha(fa)
 item={'case':name,'phase':phase,'read_count':len(rows),'input_hashes':{'BAM':sha(bam),'FASTA':sha(fa)},'comparisons':[]}
 # Both native attempts occur before any original command for this fixture; no oracle preparation exists here.
 native={}
 for model in ['CONSERVATIVE','NONE']:
  out=folder/('native-'+model+'.vcf');out.unlink(missing_ok=True);env=dict(os.environ,GATK_RS_AUDIT_PADDING=str(padding),PATH='',GATK_RS_AUDIT_BAM=str(bam),GATK_RS_AUDIT_FASTA=str(fa),GATK_RS_AUDIT_MODEL=model,GATK_RS_AUDIT_OUTPUT=str(out))
  cmd=[binary,'--ignored','--exact','audit','--nocapture'];p=proc(cmd,env=env)
  if p.returncode:assert not out.exists();records={}
  else:records,_=decode(out)
  if name in expected_reject:assert p.returncode!=0,(name,model)
  elif p.returncode:unexpected_refusals.append({'case':name,'model':model,'error':p.stderr[-2000:]})
  native[model]={'exit':p.returncode,'error':p.stderr[-2000:],'records':records,'artifact_written':out.exists(),'PATH_empty':True}
 item['native']=native
 run(gatk+['BuildBamIndex','-I',bam,'-O',str(bam)+'.bai'])
 for mode,args,model in [('default',[],'CONSERVATIVE'),('controlled',controlled,'NONE')]:
  out=folder/('original-'+mode+'.vcf');cmd=gatk+['HaplotypeCaller','-R',fa,'-I',bam,'-O',out]+args;p=proc(cmd);assert p.returncode==0,(name,p.stderr[-3000:]);original,_=decode(out);comp=comparison(original,native[model]['records'])
  target=['CHROM','POS','REF','ALT','FORMAT/GT','FORMAT/PL','FORMAT/GQ','FORMAT/AD'];differences=[{'site':row['site'],'field':f,**v} for row in comp['records'] for f,v in row['fields'].items() if f in target and v['status']!='equal']
  if native[model]['exit']==0:mismatches+=len(differences)
  item['comparisons'].append({'mode':mode,'command':[str(x).replace(str(R)+'/','') for x in cmd],'native_admitted':native[model]['exit']==0,'target_differences':differences,'all_fields':comp})
  if native[model]['exit']==0:run(gatk+['VariantsToTable','-V',folder/('native-'+model+'.vcf'),'-F','CHROM','-F','POS','-GF','GT','-GF','PL','-GF','GQ','-GF','AD','-O',folder/(mode+'.table')])
 assert before==(sha(bam),sha(fa));profiles.append(item);print(name,'native',native['CONSERVATIVE']['exit'],native['NONE']['exit'],flush=True)
 (W/'checkpoint.json').write_text(json.dumps(profiles,indent=2)+'\n')
summary={'padding':padding,'stage':91,'public_opt_in_enabled':False,'compatibility_gate_passed':mismatches==0 and not unexpected_refusals,'unexpected_refusals':unexpected_refusals,'admitted_target_field_mismatches':mismatches,'profiles':profiles,'scope':'independent test-only BAM/FASTA adapter; no candidate/site/quality hints or original runtime dependencies; a failed gate prevents public mixed caller opt-in'}
if padding==0:
 compact={'stage':91,'padding':0,'admitted_target_field_mismatches':mismatches,'profiles':[{'case':p['case'],'input_hashes':p['input_hashes'],'comparisons':[{'mode':c['mode'],'native_admitted':c['native_admitted'],'target_differences':c['target_differences']} for c in p['comparisons']]} for p in profiles]}
 (R/'docs/independent-mixed-window-ablation.json').write_text(json.dumps(compact,indent=2)+'\n')
else:(R/'docs/independent-mixed-audit-results.json').write_text(json.dumps(summary,indent=2)+'\n')
print('compatibility gate',mismatches==0 and not unexpected_refusals,'mismatches',mismatches)
