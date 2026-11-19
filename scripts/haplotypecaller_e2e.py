#!/usr/bin/env python3
"""Full pinned HaplotypeCaller command vs identical synthetic BAM/FASTA Rust inputs."""
import hashlib,json,pathlib,platform,random,subprocess
from bam_fixtures import header,record,bgzf,block
from fasta_fixtures import write_reference
R=pathlib.Path(__file__).resolve().parents[1];W=R/'tests/work/haplotypecaller-e2e';W.mkdir(parents=True,exist_ok=True)
J=R/'upstream/gatk-4.7.0.0/gatk-package-4.7.0.0-local.jar';lock=json.loads((R/'docs/upstream-lock.json').read_text());assert hashlib.sha256(J.read_bytes()).hexdigest()==lock['local_jar_sha256']
def proc(cmd,data=None):return subprocess.run(list(map(str,cmd)),cwd=R,input=data,text=True,capture_output=True,timeout=240)
def run(cmd,data=None):
 p=proc(cmd,data)
 if p.returncode:raise RuntimeError(f'{cmd}: {p.stderr[-4000:]}')
 return p.stdout
b=run([R/'scripts/cargo-local','build','--release','--locked','--example','bam_multi_region','--message-format=json']);binary=next(x['executable'] for x in map(json.loads,b.splitlines()) if x.get('executable'))
gatk=['java','-XX:-UsePerfData','-Xmx512m','-jar',str(J.relative_to(R))]
controlled=['--pair-hmm-implementation','EXACT','--pcr-indel-model','NONE','--kmer-size','15','--smith-waterman','JAVA','--native-pair-hmm-threads','1']
rng=random.Random(470084);genome=''.join(rng.choice('ACGT') for _ in range(1000));text='@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:1000\n@RG\tID:r\tSM:sample_A\tPL:ILLUMINA\n';h=header(text)
def mutate(s,indices):
 a=list(s)
 for i in indices:a[i]='ACGT'[('ACGT'.index(a[i])+1)%4]
 return ''.join(a)
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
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
profiles=[];repeats=0;total_improved=0
for kind,origin,offsets,chunk in [('cis',230,[20,25],60000),('trans',230,[20,25],60000),('left_boundary',0,[15,20],60000),('right_boundary',919,[60,65],60000),('cis',230,[20,25],31),('trans',230,[20,25],31)]:
 folder=W/f'{kind}-{chunk}';folder.mkdir(exist_ok=True);bam=folder/'reads.bam';fa=folder/'ref.fa';write_reference(fa,[('chr1',genome)]);rf=genome[origin:origin+81]
 seqs=([mutate(rf,[offsets[0]])]*10+[mutate(rf,[offsets[1]])]*10) if kind=='trans' else [rf]*10+[mutate(rf,offsets)]*10
 payload=h+b''.join(record(name=f'r{i}',pos=origin,seq=s,cigar=((81,0),),qual=bytes([40]*81)) for i,s in enumerate(seqs));bam.write_bytes(bgzf(payload,chunk));before=sha(bam),sha(fa)
 def rel(p):return str(p.relative_to(R))
 index=pathlib.Path(str(bam)+'.bai');p=proc(gatk+['BuildBamIndex','-I',rel(bam),'-O',rel(index)]);(folder/'index.log').write_text(p.stdout+p.stderr);assert p.returncode==0
 raw=folder/'rust-raw.vcf';fixed=folder/'rust-fixed.vcf'
 rustbase=[binary,bam,fa,15,'--multi-snps'];raw.write_text(run(rustbase));fixed.write_text(run(rustbase+['--caller-fixed-likelihoods']))
 rawrows,_=decode(raw);fixedrows,fixedmeta=decode(fixed);assert set(rawrows)==set(fixedrows);assert len(fixedrows)==2
 plan=run([binary,bam,fa,15,'--plan']).splitlines()[2]
 item={'kind':kind,'bgzf_chunk_bytes':chunk,'intended_positions':[origin+i+1 for i in offsets],'rust_region_geometry':plan,'inputs':{rel(p):sha(p) for p in [bam,fa,pathlib.Path(str(fa)+'.fai'),fa.with_suffix('.dict'),index]},'rust_commands':[[str(v).replace(str(R)+'/','') for v in rustbase],[str(v).replace(str(R)+'/','') for v in rustbase+['--caller-fixed-likelihoods']]],'full_haplotypecaller':[]}
 for mode,args in [('default',[]),('controlled',controlled)]:
  out=folder/f'gatk-{mode}.vcf';cmd=gatk+['HaplotypeCaller','-R',rel(fa),'-I',rel(bam),'-O',rel(out)]+args;p=proc(cmd);log=p.stdout+p.stderr;(folder/f'gatk-{mode}.log').write_text(log);assert p.returncode==0,(cmd,log[-4000:]);original,meta=decode(out)
  assert original,('full command emitted no sites',kind,mode)
  before_diff=comparison(original,rawrows);after=comparison(original,fixedrows)
  improved=[key for key in original.keys()&fixedrows.keys() if original[key].get('FORMAT/PL')!=rawrows[key].get('FORMAT/PL') and original[key].get('FORMAT/PL')==fixedrows[key].get('FORMAT/PL')];total_improved+=len(improved)
  if kind=='cis':assert len(improved)==2,(kind,mode,after)
  entry={'mode':mode,'command':cmd,'exit':p.returncode,'log_sha256':sha(folder/f'gatk-{mode}.log'),'canonical_records_sha256':hashlib.sha256(json.dumps(original,sort_keys=True).encode()).hexdigest(),'before_fix':before_diff,'after_fix':after,'PL_differences_resolved':sorted(improved),'engine_evidence':[l for l in log.splitlines() if 'PairHMM implementation' in l or 'Using the' in l or 'filtered out of' in l],'header_scope':{'gatk_source':[s for s in meta if s.startswith('##source=')],'rust_source':[s for s in fixedmeta if s.startswith('##source=')],'byte_identical_header':meta==fixedmeta}}
  if kind=='cis' and chunk==60000:
   repeat=folder/f'gatk-{mode}-repeat.vcf';again=cmd.copy();again[again.index('-O')+1]=rel(repeat);q=proc(again);assert q.returncode==0;assert decode(repeat)[0]==original;entry['repeated_command_records_equal']=True;repeats+=1
  item['full_haplotypecaller'].append(entry)
 assert before==(sha(bam),sha(fa));profiles.append(item)
# Explicit mode retains rejection and buffers until all evidence checks pass.
folder=W/'guards';folder.mkdir(exist_ok=True);bam=folder/'reads.bam';fa=folder/'ref.fa';write_reference(fa,[('chr1',genome)]);rf=genome[230:311];seqs=[rf]*10+[mutate(rf,[20,25])]*10;base=h+b''.join(record(name=f'r{i}',pos=230,seq=s,cigar=((81,0),),qual=bytes([40]*81)) for i,s in enumerate(seqs))
cases={'partial_site_evidence':bgzf(base+record(seq=genome[215:253],pos=215,cigar=((38,0),))),'indel':bgzf(base+record(seq=rf,pos=230,cigar=((40,0),(1,1),(40,0)))),'late_truncation':bgzf(base)+block(b'\1\2')}
guards=[]
for name,data in cases.items():
 bam.write_bytes(data);before=sha(bam),sha(fa);p=proc([binary,bam,fa,15,'--multi-snps','--caller-fixed-likelihoods']);assert p.returncode==2 and not p.stdout and before==(sha(bam),sha(fa));guards.append({'case':name,'error':p.stderr.strip()})
summary={'stage':86,'gatk_jar_sha256':sha(J),'java_version':proc(['java','-version']).stderr.strip(),'platform':platform.platform(),'machine':platform.machine(),'profiles':profiles,'repeat_commands':repeats,'PL_site_comparisons_resolved':total_improved,'guards':guards,'scope':'actual full HaplotypeCaller command, default and explicitly controlled configuration; same BAM/FASTA, field-by-field comparison; remaining differences retained, not full equivalence'}
(R/'docs/haplotypecaller-e2e-results.json').write_text(json.dumps(summary,indent=2)+'\n');print(json.dumps({'profiles':len(profiles),'full_commands':len(profiles)*2+repeats,'PL_comparisons_resolved':total_improved,'guards':len(guards)}))
